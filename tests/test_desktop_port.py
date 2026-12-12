"""The window keeps its port from one start to the next, so it keeps its preferences.

Preferences live in the page's local storage, which belongs to the page's origin, port
included. When every start took a new free port, every preference (enzyme set, My enzymes and
their buffers, the identity threshold, hidden amino acids) was gone at the next start.
"""

import json
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

from vettore import app, settings


@pytest.fixture(autouse=True)
def private_home(tmp_path, monkeypatch):
    home = tmp_path / "vettore-home"
    monkeypatch.setenv("VETTORE_HOME", str(home))
    return home


def _listening(port: int = 0) -> socket.socket:
    s = socket.socket()
    s.bind(("127.0.0.1", port))
    s.listen()
    return s


def test_the_first_start_chooses_a_port_and_the_next_ones_keep_it():
    first = app.desktop_port()
    lo, hi = app.PORT_RANGE
    assert lo <= first <= hi
    assert settings.saved_port() == first
    assert app.desktop_port() == first
    assert app.desktop_port() == first


def test_a_kept_port_another_program_holds_is_left_for_the_next_start():
    kept = app.desktop_port()
    with _listening(kept):
        assert not app.port_available(kept)
        this_time = app.desktop_port()
        assert this_time != kept
        # Not written down: the port that holds the preferences is tried again next time.
        assert settings.saved_port() == kept
    assert app.desktop_port() == kept


def test_keeping_the_port_keeps_the_last_folder(tmp_path):
    settings.remember_folder(tmp_path)
    port = app.desktop_port()
    assert settings.last_folder() == str(tmp_path)
    settings.remember_folder(tmp_path)
    assert settings.saved_port() == port


@pytest.mark.parametrize("stored", ["28000", True, 80, 70000, None, 12.5, [28000]])
def test_a_port_that_is_not_a_usable_number_is_chosen_again(private_home, stored):
    private_home.mkdir(parents=True, exist_ok=True)
    (private_home / "state.json").write_text(json.dumps({"port": stored}), encoding="utf-8")
    assert settings.saved_port() is None
    port = app.desktop_port()
    assert settings.saved_port() == port


def test_a_damaged_state_file_does_not_stop_the_start(private_home):
    private_home.mkdir(parents=True, exist_ok=True)
    (private_home / "state.json").write_text("{not json", encoding="utf-8")
    port = app.desktop_port()
    assert settings.saved_port() == port


@pytest.mark.filterwarnings("ignore::pytest.PytestUnhandledThreadExceptionWarning")
def test_a_server_that_cannot_listen_says_so_at_once():
    # It used to wait the whole 15 s for an answer that could not come.
    with _listening() as holder:
        port = holder.getsockname()[1]
        started = time.monotonic()
        with pytest.raises(RuntimeError):
            app.start_server(port, "t")
        assert time.monotonic() - started < 10


def _url_of_a_start(home: Path) -> str:
    env = {**os.environ, "VETTORE_HOME": str(home)}
    proc = subprocess.Popen([sys.executable, "-m", "vettore.app", "--no-window", "--token", "t"],
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    try:
        return proc.stdout.readline().strip()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait(timeout=10)


def test_two_starts_of_the_app_open_the_same_address(private_home):
    first = _url_of_a_start(private_home)
    second = _url_of_a_start(private_home)
    assert first.startswith("http://127.0.0.1:")
    assert first == second
