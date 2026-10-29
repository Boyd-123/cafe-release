from __future__ import annotations

import os
import shutil
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import webbrowser
from collections import deque
from pathlib import Path
from typing import Sequence

from cafe._logging import logger


class _CellxgeneProcess(subprocess.Popen):
    """Keep Popen's API; forward POSIX stop signals to launcher children too."""

    def send_signal(self, sig):
        if os.name == "posix" and self.poll() is None:
            try:
                os.killpg(self.pid, sig)
            except ProcessLookupError:
                pass
        else:
            super().send_signal(sig)


def _ensure_port_available(host, port):
    try:
        connection = socket.create_connection((host, port), timeout=0.2)
    except OSError:
        return
    connection.close()
    raise RuntimeError(f"Port {host}:{port} is already in use; choose another port.")


def _wait_for_server(process, url, timeout, output):
    """Wait for HTTP readiness, not just a live launcher process. Ignore proxy settings."""
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        code = process.poll()
        if code is not None:
            raise RuntimeError(f"Cellxgene exited with code {code} before startup.\n" + "".join(list(output)))
        try:
            with opener.open(url, timeout=min(1.0, max(0.01, deadline - time.monotonic()))) as response:
                if response.status == 200 and process.poll() is None:
                    return
        except (urllib.error.URLError, OSError):
            pass
        time.sleep(min(0.2, max(0, deadline - time.monotonic())))
    raise TimeoutError(f"Cellxgene did not become ready within {timeout:g}s at {url}.\n" + "".join(list(output)))


def _stop_process(process):
    process.terminate()
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        process.kill()
        process.wait()


def _cleanup_after_exit(process, filename):
    def cleanup():
        process.wait()
        Path(filename).unlink(missing_ok=True)

    threading.Thread(target=cleanup, daemon=True).start()


def build_cellxgene_launch_command(
    adata_filename: str | Path,
    *,
    port: int = 5005,
    use_cellxgene_cafe: bool = False,
    conda_env: str | None = None,
    extra_args: Sequence[str] | None = None,
) -> list[str]:
    """Build the command used to launch native cellxgene or cafe-cellxgene."""

    launcher = "cafe-cellxgene" if use_cellxgene_cafe else "cellxgene"
    command = [launcher, "launch", str(adata_filename), "--port", str(port)]
    if extra_args:
        command.extend(str(item) for item in extra_args)
    if conda_env:
        return ["conda", "run", "-n", str(conda_env), "--no-capture-output", *command]
    return command


def launch_cellxgene(
    adata_filename: str | Path,
    *,
    port: int = 5005,
    use_cellxgene_cafe: bool = False,
    conda_env: str | None = None,
    open_browser: bool = True,
    host: str = "127.0.0.1",
    startup_wait: float = 5.0,
    extra_args: Sequence[str] | None = None,
    wait: bool = True,
    startup_timeout: float = 120.0,
):
    """Launch cellxgene or cafe-cellxgene for an existing h5ad file.

    Parameters
    ----------
    adata_filename
        Path to a readable h5ad file.
    port
        HTTP port passed to the launcher.
    use_cellxgene_cafe
        If true, run ``cafe-cellxgene launch``. Otherwise run native
        ``cellxgene launch``.
    conda_env
        Optional conda environment. When provided, the command is wrapped with
        ``conda run -n <env> --no-capture-output``.
    open_browser
        Open the local browser only after the HTTP service is ready.
    host
        Browser host used to build the URL.
    startup_wait
        Additional delay before opening the browser (legacy option).
    extra_args
        Extra arguments appended to the underlying launcher command.
    wait
        Keep the calling cell/terminal blocked until server exit (default).
        False returns a Popen-compatible process once HTTP startup succeeds.
    startup_timeout
        Maximum seconds to wait for HTTP readiness. Startup failures stop the
        spawned process. On POSIX, terminate()/kill() also signal its children.
    """

    adata_path = Path(adata_filename)
    if not adata_path.exists():
        raise FileNotFoundError(f"h5ad file does not exist: {adata_path}")
    if startup_timeout <= 0:
        raise ValueError("startup_timeout must be positive")
    _ensure_port_available(host, port)

    command = build_cellxgene_launch_command(
        adata_path,
        port=port,
        use_cellxgene_cafe=use_cellxgene_cafe,
        conda_env=conda_env,
        extra_args=extra_args,
    )
    if conda_env is None:
        # Notebook kernels need not inherit the activated environment's PATH.
        adjacent = Path(sys.executable).parent / command[0]
        if adjacent.is_file():
            command[0] = str(adjacent)
    elif shutil.which("conda") is None:
        # A conda notebook kernel may not expose conda on PATH either.
        conda = Path(sys.prefix).parent.parent / "bin" / "conda"
        if conda.is_file():
            command[0] = str(conda)
    launcher_name = "cafe-cellxgene" if use_cellxgene_cafe else "cellxgene"
    logger.info(f"Launch {launcher_name} with command: {' '.join(command)}")
    process = _CellxgeneProcess(
        command,
        shell=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=os.name == "posix",
    )

    output = deque(maxlen=40)
    _stream_pipe(process.stdout, "[cellxgene stdout] ", output)
    _stream_pipe(process.stderr, "[cellxgene stderr] ", output)
    url = f"http://{host}:{port}"
    try:
        _wait_for_server(process, url + ("/api/cafe/manifest" if use_cellxgene_cafe else "/"), startup_timeout, output)
        logger.info(f"Cellxgene server ready: {url}")
        if open_browser:
            time.sleep(max(0, startup_wait))
            webbrowser.open(url)
        if wait:
            process.wait()
    except KeyboardInterrupt:
        logger.info("Stopping cellxgene server")
        _stop_process(process)
        raise
    except Exception:
        _stop_process(process)
        raise
    return process


def _stream_pipe(pipe, prefix: str, output) -> None:
    if pipe is None:
        return

    def print_output() -> None:
        for line in iter(pipe.readline, ""):
            if line:
                output.append(line)
                logger.debug(f"{prefix}{line.rstrip()}")
        pipe.close()

    threading.Thread(target=print_output, daemon=True).start()
