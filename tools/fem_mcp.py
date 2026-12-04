# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==2.3.0"]
# ///

from contextlib import ExitStack
import fcntl
import json
import os
from pathlib import Path
import re
import signal
import shutil
import subprocess
import sys
from threading import Thread
import time
from uuid import uuid4
from xml.etree import ElementTree

from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations


SCRIPT = Path(__file__).resolve()
PROJECT = SCRIPT.parents[1]
SOLVER = PROJECT / os.environ.get("FEM_MCP_SOLVER", "build/fem_run")
RUNS = PROJECT / os.environ.get("FEM_MCP_RUNS", "build/mcp_runs")
CANCEL_REQUEST = Path(".cancel")
CANCELLABLE = b"cancellable\n"


def stage_case(source: Path) -> dict:
    # Keep input references relative to the original JSON and route all output locally.
    config = json.loads(source.read_text(encoding="utf-8"))
    mesh = config["mesh"]
    mesh["path"] = str(source.parent / mesh["path"])
    for material in config["materials"].values():
        orientation = material.get("orientation", {})
        if orientation.get("type") == "euler_bunge" and "file" in orientation:
            orientation["file"] = str(source.parent / orientation["file"])
        if material["type"] == "mct" and "config_path" in material.get("params", {}):
            params = material["params"]
            params["config_path"] = str(source.parent / params["config_path"])

    output = config["output"]
    stem = output["stem"]
    if not stem or stem in {".", ".."} or any(char in stem for char in "/\\\x00"):
        raise ValueError("output.stem must be a file name without path separators")
    output["directory"] = "."
    if "probes" in config:
        config["probes"]["csv"] = "probes.csv"
    return config


def wait_for_solver(process: subprocess.Popen, cancel: Path) -> bool:
    while True:
        try:
            process.wait(timeout=0.2)
            return False
        except subprocess.TimeoutExpired:
            if cancel.exists():
                break

    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        process.wait()
        return False
    # Keep the leader unreaped during the grace period so its group ID can't be reused.
    time.sleep(1)
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    process.wait()
    return True


def completed_result(run_dir: Path, config: dict, exit_code: int) -> dict[str, str]:
    if exit_code:
        raise RuntimeError(f"fem_run exited with code {exit_code}. See run.log.")
    pvd = run_dir / f"{config['output']['stem']}.pvd"
    frames = ElementTree.parse(pvd).findall("./Collection/DataSet")
    if not frames or any(not (run_dir / frame.attrib["file"]).stat().st_size for frame in frames):
        raise RuntimeError("The PVD series contains no frames or references an empty frame.")
    result = {"state": "succeeded", "pvd_path": str(pvd)}
    if "probes" in config:
        csv = run_dir / config["probes"]["csv"]
        if not csv.stat().st_size:
            raise RuntimeError("The probes CSV is empty.")
        result["csv_path"] = str(csv)
    return result


def run_worker(lock_fds: tuple[int, ...], run_dir: Path) -> dict[str, str | int]:
    # Both processes hold the locks until the solver exits, even if the worker dies.
    result: dict[str, str | int] = {"state": "failed"}
    try:
        config = json.loads((run_dir / "case.json").read_text(encoding="utf-8"))
        cancel = run_dir / CANCEL_REQUEST
        cancelled = cancel.exists()
        if not cancelled:
            with subprocess.Popen([SOLVER, "case.json"], cwd=run_dir, pass_fds=lock_fds, start_new_session=True) as process:
                cancelled = wait_for_solver(process, cancel)
            exit_code = process.returncode
            result["exit_code"] = exit_code
            if not cancelled:
                result.update(completed_result(run_dir, config, exit_code))
        if cancelled:
            result["state"] = "cancelled"
            print("[fem_mcp] Run stopped by user.", file=sys.stderr, flush=True)
    except (OSError, RuntimeError, ElementTree.ParseError, KeyError) as error:
        result["error"] = str(error)
        print(f"[fem_mcp] {error}", file=sys.stderr, flush=True)

    return result


def write_status(run_dir: Path, result: dict[str, str | int]) -> None:
    pending = run_dir / "status.tmp"
    pending.write_text(json.dumps(result), encoding="utf-8")
    pending.replace(run_dir / "status.json")


def batch_worker(solver_fd: int, entries: list[tuple[Path, int]]) -> None:
    for index, (run_dir, run_fd) in enumerate(entries):
        try:
            with (run_dir / "run.log").open("ab") as log:
                os.dup2(log.fileno(), 1)
                os.dup2(log.fileno(), 2)
                (run_dir / ".queued").unlink(missing_ok=True)
                result = run_worker((solver_fd, run_fd), run_dir)
                # A new batch can launch as soon as the final run is reported complete.
                if index == len(entries) - 1:
                    os.close(solver_fd)
                write_status(run_dir, result)
        finally:
            os.close(run_fd)


def launch_cases(case_paths: list[str]) -> list[dict[str, str]]:
    configs = []
    for case_path in case_paths:
        try:
            configs.append(stage_case(PROJECT / Path(case_path).expanduser()))
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
            raise ToolError(f"Cannot prepare case {case_path!r}: {error}") from error

    if not SOLVER.is_file() or not os.access(SOLVER, os.X_OK):
        raise ToolError(f"fem_run is missing or not executable at {SOLVER}. Build the fem_run target.")

    RUNS.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []
    with ExitStack() as stack:
        solver_lock = stack.enter_context((RUNS / ".solver.lock").open("ab"))
        try:
            fcntl.flock(solver_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ToolError("A FEM run or batch is already active. Wait for it before starting another.") from error
        entries = []
        try:
            for index, config in enumerate(configs):
                run_dir = (RUNS / uuid4().hex).resolve()
                run_dir.mkdir(mode=0o700)
                created.append(run_dir)
                (run_dir / "case.json").write_text(json.dumps(config), encoding="utf-8")
                lock = stack.enter_context((run_dir / ".running").open("xb"))
                fcntl.flock(lock, fcntl.LOCK_EX)
                lock.write(CANCELLABLE)
                lock.flush()
                if index:
                    (run_dir / ".queued").touch()
                (run_dir / "run.log").touch()
                entries.append((run_dir, lock.fileno()))
            solver_fd = solver_lock.fileno()
            args = [sys.executable, SCRIPT, "--batch-worker", str(solver_fd)]
            for directory, fd in entries:
                args.extend((str(directory), str(fd)))
            worker = subprocess.Popen(args, cwd=RUNS, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                      stderr=subprocess.DEVNULL, pass_fds=(solver_fd, *(fd for _, fd in entries)),
                                      start_new_session=True)
        except Exception:
            for run_dir in created:
                shutil.rmtree(run_dir)
            raise
    # Reap the detached coordinator while this MCP server is alive.
    Thread(target=worker.wait, daemon=True).start()
    return [{"run_id": path.name, "state": "queued" if index else "running", "log_path": str(path / "run.log")}
            for index, (path, _) in enumerate(entries)]


def fem_start(case_path: str) -> dict[str, str]:
    """Start a local FEM run from JSON. Save the returned run_id to check its status."""
    return launch_cases([case_path])[0]


def fem_start_batch(case_paths: list[str]) -> dict[str, list[dict[str, str]]]:
    """Stage 1 to 32 FEM cases and run them sequentially in the given order."""
    if not 1 <= len(case_paths) <= 32:
        raise ToolError("Provide 1 to 32 FEM cases per batch.")
    return {"runs": launch_cases(case_paths)}


def fem_status(run_id: str) -> dict[str, str | int]:
    """Check a run using the exact run_id returned by fem_start. A succeeded run returns pvd_path for ParaView and csv_path if probes were configured. Check again later if queued or running."""
    if not re.fullmatch(r"[0-9a-f]{32}", run_id):
        raise ToolError("Use the run_id returned by fem_start.")
    run_dir = RUNS / run_id
    result = {"run_id": run_id, "log_path": str(run_dir / "run.log")}
    try:
        with (run_dir / ".running").open("rb") as run_lock:
            try:
                fcntl.flock(run_lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                return {**result, "state": "queued" if (run_dir / ".queued").is_file() else "running"}
    except FileNotFoundError as error:
        raise ToolError(f"Unknown run_id: {run_id}") from error

    status_path = run_dir / "status.json"
    if status_path.is_file():
        return {**result, **json.loads(status_path.read_text(encoding="utf-8"))}
    return {**result, "state": "failed", "error": "The worker stopped before recording a result. See run.log."}


def fem_stop(run_id: str) -> dict[str, str | int]:
    """Stop the active FEM run identified by run_id. Return its final status and leave its files in place."""
    status = fem_status(run_id)
    if status["state"] != "running":
        return status
    run_dir = RUNS / run_id
    if (run_dir / ".running").read_bytes() != CANCELLABLE:
        raise ToolError("This run was started by an older FEM worker and cannot be stopped through MCP.")
    (run_dir / CANCEL_REQUEST).touch()
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        status = fem_status(run_id)
        if status["state"] != "running":
            return status
        time.sleep(0.1)
    raise ToolError("The FEM worker did not finish stopping the run. Check its status and run.log.")


def serve() -> None:
    mcp = MCPServer("fem")
    mcp.tool(annotations=ToolAnnotations(destructiveHint=False, openWorldHint=False))(fem_start)
    mcp.tool(annotations=ToolAnnotations(destructiveHint=False, openWorldHint=False))(fem_start_batch)
    mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False))(fem_status)
    mcp.tool(annotations=ToolAnnotations(destructiveHint=True, idempotentHint=True, openWorldHint=False))(fem_stop)
    mcp.run(transport="stdio")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        write_status(Path.cwd(), run_worker(tuple(map(int, sys.argv[2:])), Path.cwd()))
    elif sys.argv[1:2] == ["--batch-worker"]:
        batch_worker(int(sys.argv[2]), [(Path(path), int(fd)) for path, fd in zip(sys.argv[3::2], sys.argv[4::2])])
    else:
        serve()
