"""The window opens on the same port at every start, so it keeps its preferences.

Preferences live in the page's local storage, which belongs to the page's origin, port
included. When every start took a new free port, every preference (enzyme set, My enzymes and
their buffers, the identity threshold, hidden amino acids) was gone at the next start.
"""

import http.server
import os
import socket
import subprocess
import sys
import threading
from pathlib import Path

import pytest

from vettore import app


@pytest.fixture(autouse=True)
def private_home(tmp_path, monkeypatch):
    home = tmp_path / "vettore-home"
    monkeypatch.setenv("VETTORE_HOME", str(home))
    return home


def test_every_start_of_one_user_gets_the_same_port():
    port = app.desktop_port()
    lo, hi = app.PORT_RANGE
    assert lo <= port <= hi
    assert app.desktop_port() == port


def test_the_port_does_not_hang_on_a_settings_file(private_home):
    port = app.desktop_port()
    # A damaged or emptied state.json (a full disk while saving the last folder) must not be
    # able to move the port, and every preference with it.
    (private_home / "state.json").write_text('{\n "po', encoding="utf-8")
    assert app.desktop_port() == port
    (private_home / "state.json").unlink()
    assert app.desktop_port() == port


def test_two_users_get_different_ports(tmp_path, monkeypatch):
    ports = set()
    for name in ("anna", "marco", "giulia", "luca"):
        monkeypatch.setenv("VETTORE_HOME", str(tmp_path / name / ".vettore"))
        ports.add(app.desktop_port())
    assert len(ports) == 4


def _foreign_server() -> http.server.HTTPServer:
    """Another program answering 200 to anything, on 127.0.0.1."""
    seen: list[str] = []

    class Answer(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            seen.append(self.path)
            self.send_response(200)
            self.end_headers()
            self.wfile.write(b"{}")

        def log_message(self, *args):
            pass

    server = http.server.HTTPServer(("127.0.0.1", 0), Answer)
    server.seen = seen
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server


def test_a_port_another_program_answers_on_is_refused_before_any_request():
    # The server used to take any answer to its health check as its own, sending the token
    # to whatever answered.
    foreign = _foreign_server()
    try:
        port = foreign.server_address[1]
        with pytest.raises(OSError):
            app.start_server(port, "secret")
        assert foreign.seen == []
    finally:
        foreign.shutdown()
        foreign.server_close()


def _start(home: Path) -> subprocess.Popen:
    env = {**os.environ, "VETTORE_HOME": str(home)}
    return subprocess.Popen([sys.executable, "-m", "vettore.app", "--no-window", "--token", "t"],
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def _stop(proc: subprocess.Popen) -> str:
    proc.terminate()
    try:
        _, err = proc.communicate(timeout=10)
    except subprocess.TimeoutExpired:
        proc.kill()
        _, err = proc.communicate(timeout=10)
    return err


def test_the_app_opens_on_the_users_port(private_home):
    proc = _start(private_home)
    try:
        url = proc.stdout.readline().strip()
    finally:
        _stop(proc)
    assert url == f"http://127.0.0.1:{app.desktop_port()}/?token=t"


def test_when_another_program_holds_the_port_the_app_starts_on_another(private_home):
    with socket.socket() as holder:
        holder.bind(("127.0.0.1", app.desktop_port()))
        holder.listen()
        proc = _start(private_home)
        try:
            url = proc.stdout.readline().strip()
        finally:
            log = _stop(proc)
    assert url.startswith("http://127.0.0.1:")
    assert url != f"http://127.0.0.1:{app.desktop_port()}/?token=t"
    assert "will not keep preference changes" in log
