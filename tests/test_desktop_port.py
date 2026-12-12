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


def test_two_users_get_different_ports():
    users = [Path("/home") / name / ".vettore" for name in ("anna", "marco", "giulia", "luca")]
    assert len({app.port_for(folder) for folder in users}) == 4


@pytest.mark.skipif(sys.platform == "win32", reason="symbolic links need privileges on Windows")
def test_one_folder_reached_two_ways_is_one_port(private_home, tmp_path):
    private_home.mkdir(parents=True, exist_ok=True)
    link = tmp_path / "link-to-home"
    link.symlink_to(private_home, target_is_directory=True)
    assert app.port_for(link) == app.port_for(private_home) == app.desktop_port()


@pytest.mark.skipif(sys.platform == "win32", reason="Windows paths are always Unicode")
def test_a_folder_name_that_is_not_utf8_still_starts(tmp_path, monkeypatch):
    # An old Latin-1 home on Linux ("café" written in one byte) used to stop the start.
    home = Path(os.fsdecode(bytes(tmp_path) + b"/caf\xe9"))
    monkeypatch.setenv("VETTORE_HOME", str(home))
    lo, hi = app.PORT_RANGE
    assert lo <= app.desktop_port() <= hi


def test_a_port_an_always_on_local_service_uses_is_skipped(monkeypatch):
    folder = Path("/home/anna/.vettore")
    usual = app.port_for(folder)
    monkeypatch.setattr(app, "BUSY_PORTS", frozenset({usual, usual + 1}))
    assert app.port_for(folder) == (usual + 2 if usual + 2 <= app.PORT_RANGE[1] else app.PORT_RANGE[0])
    assert all(app.port_for(Path(f"/home/u{i}/.vettore")) not in app.BUSY_PORTS for i in range(200))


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
            app._listen_for_window(port)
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
