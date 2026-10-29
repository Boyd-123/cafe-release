"""Snapshot ownership and background lifetime for the notebook entry point."""

import threading
import time
from types import SimpleNamespace

import pytest

from cafe.data import FateAnnData


def snapshot_stub(writer):
    snapshot = SimpleNamespace(write_h5ad=writer)
    return SimpleNamespace(copy=lambda: snapshot)


def test_background_snapshot_survives_return_and_is_removed_after_exit(monkeypatch, tmp_path):
    finished = threading.Event()
    process = SimpleNamespace(wait=lambda: finished.wait(2))
    paths = []

    def launch(path, **kwargs):
        assert kwargs["wait"] is False
        paths.append(path)
        return process

    monkeypatch.setattr("cafe.util.launch.launch_cellxgene", launch)
    data = snapshot_stub(lambda path: path.write_text("snapshot"))
    path = tmp_path / "snapshot.h5ad"
    result = FateAnnData.launch_cellxgene(data, tmp_filename=path, wait=False, open_browser=False)
    assert result is process and path.exists()
    finished.set()
    deadline = time.monotonic() + 2
    while path.exists() and time.monotonic() < deadline:
        time.sleep(0.01)
    assert not path.exists()


def test_existing_explicit_file_is_never_overwritten(tmp_path):
    path = tmp_path / "existing.h5ad"
    path.write_text("original")
    data = snapshot_stub(lambda name: name.write_text("overwritten"))
    with pytest.raises(FileExistsError):
        FateAnnData.launch_cellxgene(data, tmp_filename=path, wait=False)
    assert path.read_text() == "original"


def test_unique_default_snapshot_and_failure_cleanup(monkeypatch):
    paths = []

    def fail(path, **kwargs):
        paths.append(path)
        raise RuntimeError("failed to launch")

    monkeypatch.setattr("cafe.util.launch.launch_cellxgene", fail)
    data = snapshot_stub(lambda path: path.write_text("snapshot"))
    for _ in range(2):
        with pytest.raises(RuntimeError, match="failed to launch"):
            FateAnnData.launch_cellxgene(data, wait=False, open_browser=False)
    assert paths[0] != paths[1]
    assert all(not path.exists() for path in paths)


def test_blocking_legacy_alias_and_keep_file(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr("cafe.util.launch.launch_cellxgene", lambda path, **kwargs: calls.append(kwargs) or "process")
    data = snapshot_stub(lambda path: path.write_text("snapshot"))
    path = tmp_path / "kept.h5ad"
    assert FateAnnData.launch_cellxgene(data, tmp_filename=path, trajectory=True, keep_file=True, open_browser=False) == "process"
    assert calls[0]["use_cellxgene_cafe"] is True
    assert calls[0]["wait"] is True
    assert path.exists()
