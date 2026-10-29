from pathlib import Path

import pytest

from cafe.util.launch import build_cellxgene_launch_command, launch_cellxgene


def test_build_native_cellxgene_command() -> None:
    command = build_cellxgene_launch_command("dataset.h5ad", port=5005)

    assert command == ["cellxgene", "launch", "dataset.h5ad", "--port", "5005"]


def test_build_cafe_cellxgene_command() -> None:
    command = build_cellxgene_launch_command("dataset.h5ad", port=5006, use_cellxgene_cafe=True)

    assert command == ["cafe-cellxgene", "launch", "dataset.h5ad", "--port", "5006"]


def test_build_command_can_run_through_conda_env() -> None:
    command = build_cellxgene_launch_command("dataset.h5ad", port=5007, use_cellxgene_cafe=True, conda_env="cafe")

    assert command == [
        "conda",
        "run",
        "-n",
        "cafe",
        "--no-capture-output",
        "cafe-cellxgene",
        "launch",
        "dataset.h5ad",
        "--port",
        "5007",
    ]


def test_launch_cellxgene_starts_process_without_shell(monkeypatch, tmp_path: Path) -> None:
    dataset = tmp_path / "dataset.h5ad"
    dataset.write_text("fake", encoding="utf-8")
    popen_calls = []

    class FakeProcess:
        stdout = None
        stderr = None

        def poll(self):
            return None

        def wait(self):
            return 0

    def fake_popen(command, **kwargs):
        popen_calls.append((command, kwargs))
        return FakeProcess()

    monkeypatch.setattr("cafe.util.launch._CellxgeneProcess", fake_popen)
    monkeypatch.setattr("cafe.util.launch._ensure_port_available", lambda *args: None)
    monkeypatch.setattr("cafe.util.launch._wait_for_server", lambda *args: None)

    process = launch_cellxgene(dataset, port=5010, use_cellxgene_cafe=True, open_browser=False)

    assert isinstance(process, FakeProcess)
    assert Path(popen_calls[0][0][0]).name == "cafe-cellxgene"
    assert popen_calls[0][0][1:] == ["launch", str(dataset), "--port", "5010"]
    assert popen_calls[0][1]["shell"] is False


def test_launch_cellxgene_rejects_missing_dataset(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        launch_cellxgene(tmp_path / "missing.h5ad", open_browser=False)


def test_background_launch_returns_after_readiness_without_waiting_for_exit(monkeypatch, tmp_path):
    from unittest.mock import Mock

    import cafe.util.launch as module

    dataset = tmp_path / "data.h5ad"
    dataset.write_text("snapshot")
    process = Mock(stdout=None, stderr=None)
    process.poll.return_value = None
    monkeypatch.setattr(module, "_CellxgeneProcess", Mock(return_value=process), raising=False)
    monkeypatch.setattr(module, "_ensure_port_available", Mock(), raising=False)
    ready = Mock()
    monkeypatch.setattr(module, "_wait_for_server", ready, raising=False)
    result = launch_cellxgene(dataset, wait=False, open_browser=False)
    assert result is process
    ready.assert_called_once()
    process.wait.assert_not_called()


def test_busy_port_does_not_start_a_process(monkeypatch, tmp_path):
    import socket
    from unittest.mock import Mock

    import cafe.util.launch as module

    dataset = tmp_path / "data.h5ad"
    dataset.write_text("snapshot")
    spawn = Mock()
    monkeypatch.setattr(module, "_CellxgeneProcess", spawn, raising=False)
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        listener.listen()
        with pytest.raises(RuntimeError, match="already in use"):
            launch_cellxgene(dataset, port=listener.getsockname()[1], wait=False, open_browser=False)
    spawn.assert_not_called()


def test_readiness_failure_stops_the_spawned_process(monkeypatch, tmp_path):
    from unittest.mock import Mock

    import cafe.util.launch as module

    dataset = tmp_path / "data.h5ad"
    dataset.write_text("snapshot")
    process = Mock(stdout=None, stderr=None)
    monkeypatch.setattr(module, "_CellxgeneProcess", Mock(return_value=process), raising=False)
    monkeypatch.setattr(module, "_ensure_port_available", Mock(), raising=False)
    monkeypatch.setattr(module, "_wait_for_server", Mock(side_effect=TimeoutError("not ready")), raising=False)
    with pytest.raises(TimeoutError, match="not ready"):
        launch_cellxgene(dataset, wait=False, open_browser=False)
    process.terminate.assert_called_once()
    process.wait.assert_called_once()


def test_readiness_reports_early_process_exit():
    from unittest.mock import Mock

    import cafe.util.launch as module

    process = Mock()
    process.poll.return_value = 2
    with pytest.raises(RuntimeError, match="exited.*2"):
        module._wait_for_server(process, "http://127.0.0.1:1/", 1, ["startup failed"])


def test_readiness_timeout_is_bounded(monkeypatch):
    from unittest.mock import Mock
    from urllib.error import URLError

    import cafe.util.launch as module

    process = Mock()
    process.poll.return_value = None
    opener = Mock()
    opener.open.side_effect = URLError("not listening")
    monkeypatch.setattr("urllib.request.build_opener", Mock(return_value=opener))
    with pytest.raises(TimeoutError):
        module._wait_for_server(process, "http://127.0.0.1:1/", 0.01, [])


def test_terminate_stops_launcher_children(tmp_path):
    import os
    import socket
    import subprocess
    import sys
    import time

    from cafe.util.launch import _CellxgeneProcess, _wait_for_server

    if os.name != "posix":
        pytest.skip("POSIX process-group lifecycle")
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        port = listener.getsockname()[1]
    child = [sys.executable, "-m", "http.server", str(port), "--bind", "127.0.0.1", "--directory", str(tmp_path)]
    launcher = "import subprocess; subprocess.Popen(" + repr(child) + ").wait()"
    process = _CellxgeneProcess([sys.executable, "-c", launcher], start_new_session=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        _wait_for_server(process, f"http://127.0.0.1:{port}/", 10, [])
    finally:
        process.terminate()
        process.wait(timeout=5)
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        with socket.socket() as connection:
            if connection.connect_ex(("127.0.0.1", port)) != 0:
                break
        time.sleep(0.01)
    else:
        pytest.fail("Launcher child still owns the HTTP port after termination")
