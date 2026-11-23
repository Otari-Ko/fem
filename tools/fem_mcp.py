# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==2.3.0"]
# ///

import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from threading import Thread
from uuid import uuid4
from xml.etree import ElementTree

from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations


SCRIPT = Path(__file__).resolve()
PROJECT = SCRIPT.parents[1]
SOLVER = PROJECT / os.environ.get("FEM_MCP_SOLVER", "build/fem_run")
RUNS = PROJECT / os.environ.get("FEM_MCP_RUNS", "build/mcp_runs")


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


def run_worker(lock_fds: tuple[int, ...]) -> None:
    # Both processes hold the locks until the solver exits, even if the worker dies.
    result: dict[str, str | int] = {"state": "failed"}
    try:
        run_dir = Path.cwd()
        config = json.loads(Path("case.json").read_text(encoding="utf-8"))
        process = subprocess.run([SOLVER, "case.json"], pass_fds=lock_fds)
        result["exit_code"] = process.returncode
        if process.returncode:
            raise RuntimeError(f"fem_run exited with code {process.returncode}. See run.log.")

        pvd = run_dir / f"{config['output']['stem']}.pvd"
        frames = ElementTree.parse(pvd).findall("./Collection/DataSet")
        if not frames or any(not (run_dir / frame.attrib["file"]).stat().st_size for frame in frames):
            raise RuntimeError("The PVD series contains no frames or references an empty frame.")
        csv = run_dir / config["probes"]["csv"] if "probes" in config else None
        if csv is not None:
            if not csv.stat().st_size:
                raise RuntimeError("The probes CSV is empty.")
            result["csv_path"] = str(csv)
        result.update(state="succeeded", pvd_path=str(pvd))
    except (OSError, RuntimeError, ElementTree.ParseError, KeyError) as error:
        result["error"] = str(error)
        print(f"[fem_mcp] {error}", file=sys.stderr, flush=True)

    pending = Path("status.tmp")
    pending.write_text(json.dumps(result), encoding="utf-8")
    pending.replace("status.json")


def fem_start(case_path: str) -> dict[str, str]:
    """Start a local FEM run from a JSON file that references a Gmsh mesh. Use an absolute path or a path relative to the FEM project. Save the returned run_id and pass it to fem_status."""
    try:
        source = PROJECT / Path(case_path).expanduser()
        config = stage_case(source)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        raise ToolError(f"Cannot prepare case {case_path!r}: {error}") from error

    if not SOLVER.is_file() or not os.access(SOLVER, os.X_OK):
        raise ToolError(f"fem_run is missing or not executable at {SOLVER}. Build the fem_run target.")

    RUNS.mkdir(parents=True, exist_ok=True)
    with (RUNS / ".solver.lock").open("ab") as solver_lock:
        try:
            fcntl.flock(solver_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ToolError("A FEM run is already active. Wait for it before starting another.") from error

        run_id = uuid4().hex
        run_dir = RUNS / run_id
        run_dir.mkdir(mode=0o700)
        (run_dir / "case.json").write_text(json.dumps(config), encoding="utf-8")
        log_path = run_dir / "run.log"
        with (run_dir / ".running").open("xb") as run_lock, log_path.open("xb") as log:
            fcntl.flock(run_lock, fcntl.LOCK_EX)
            lock_fds = (solver_lock.fileno(), run_lock.fileno())
            worker = subprocess.Popen(
                [sys.executable, SCRIPT, "--worker", *map(str, lock_fds)],
                cwd=run_dir,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                pass_fds=lock_fds,
                start_new_session=True,
            )
        # Reap the detached worker while this MCP server is still alive.
        Thread(target=worker.wait, daemon=True).start()
    return {"run_id": run_id, "state": "running", "log_path": str(log_path)}


def fem_status(run_id: str) -> dict[str, str | int]:
    """Check a run using the exact run_id returned by fem_start. A succeeded run returns pvd_path for ParaView and csv_path if probes were configured. Check again later if running."""
    if not re.fullmatch(r"[0-9a-f]{32}", run_id):
        raise ToolError("Use the run_id returned by fem_start.")
    run_dir = RUNS / run_id
    result = {"run_id": run_id, "log_path": str(run_dir / "run.log")}
    try:
        with (run_dir / ".running").open("rb") as run_lock:
            try:
                fcntl.flock(run_lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                return {**result, "state": "running"}
    except FileNotFoundError as error:
        raise ToolError(f"Unknown run_id: {run_id}") from error

    status_path = run_dir / "status.json"
    if status_path.is_file():
        return {**result, **json.loads(status_path.read_text(encoding="utf-8"))}
    return {**result, "state": "failed", "error": "The worker stopped before recording a result. See run.log."}


def serve() -> None:
    mcp = MCPServer("fem")
    mcp.tool(annotations=ToolAnnotations(destructiveHint=False, openWorldHint=False))(fem_start)
    mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, openWorldHint=False))(fem_status)
    mcp.run(transport="stdio")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        run_worker(tuple(map(int, sys.argv[2:])))
    else:
        serve()
