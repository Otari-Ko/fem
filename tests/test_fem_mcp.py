# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==2.3.0", "httpx>=0.28,<1"]
# ///

import argparse
import asyncio
from getpass import getpass
import json
import os
from pathlib import Path
from shlex import quote
import signal
import sys
from tempfile import TemporaryDirectory

import httpx
from mcp.client import Client
from mcp.client.stdio import StdioServerParameters


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = "examples/crystal_plasticity_single/shear.json"
QUASISTATIC = "examples/crystal_plasticity_single/shear_quasistatic.json"


def client_for(runs: Path, solver: Path | None = None) -> Client:
    env = {"FEM_MCP_RUNS": str(runs)}
    if solver is not None:
        env["FEM_MCP_SOLVER"] = str(solver)
    return Client(
        StdioServerParameters(
            command=sys.executable, args=[str(ROOT / "tools/fem_mcp.py")], cwd="/tmp", env=env,
        ),
        read_timeout_seconds=10,
    )


async def finish_run(client: Client, run_id: str) -> dict:
    for _ in range(100):
        reply = await client.call_tool("fem_status", {"run_id": run_id})
        assert not reply.is_error, reply.content
        state = reply.structured_content
        if state["state"] not in ("running", "queued"):
            return state
        await asyncio.sleep(0.1)
    raise TimeoutError("The run did not finish in 10 seconds")


async def check_local() -> None:
    with TemporaryDirectory(prefix="fem-mcp-test-") as temp:
        scratch = Path(temp)
        gate = scratch / "ready"
        solver = scratch / "fem_run"
        solver.write_text(
            "#!/bin/sh\n"
            "attempt=0\n"
            f"while [ ! -e {quote(str(gate))} ]; do\n"
            '  [ "$attempt" -lt 200 ] || exit 124\n'
            "  attempt=$((attempt + 1))\n"
            "  sleep 0.05\n"
            "done\n"
            f'exec {quote(str(ROOT / "build/fem_run"))} "$@"\n',
            encoding="utf-8",
        )
        solver.chmod(0o700)
        runs = scratch / "runs"
        try:
            async with client_for(runs, solver) as client:
                assert {tool.name for tool in (await client.list_tools()).tools} == {"fem_start", "fem_start_batch", "fem_status", "fem_stop"}
                reply = await client.call_tool("fem_start", {"case_path": QUASISTATIC})
                assert not reply.is_error, reply.content
                run_id = reply.structured_content["run_id"]
                assert reply.structured_content["state"] == "running"

            async with client_for(runs, solver) as client:
                reply = await client.call_tool("fem_status", {"run_id": run_id})
                assert reply.structured_content["state"] == "running"
                reply = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert reply.is_error and "already active" in reply.content[0].text
                gate.touch()
                completed = await finish_run(client, run_id)
                assert completed["state"] == "succeeded", completed
                for key in ("pvd_path", "csv_path", "log_path"):
                    artifact = Path(completed[key])
                    assert artifact.parent == runs / run_id and artifact.stat().st_size
                reply = await client.call_tool("fem_stop", {"run_id": run_id})
                assert not reply.is_error and reply.structured_content == completed

                reply = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert not reply.is_error, reply.content
                small = await finish_run(client, reply.structured_content["run_id"])
                assert small["state"] == "succeeded" and "csv_path" not in small, small

                gate.unlink()
                reply = await client.call_tool("fem_start_batch", {"case_paths": [EXAMPLE, QUASISTATIC]})
                assert not reply.is_error, reply.content
                first, second = reply.structured_content["runs"]
                assert first["state"] == "running" and second["state"] == "queued"
                queued = await client.call_tool("fem_status", {"run_id": second["run_id"]})
                assert queued.structured_content["state"] == "queued"
                assert not Path(second["log_path"]).stat().st_size
                locked = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert locked.is_error and "already active" in locked.content[0].text
                gate.touch()
                first_status = await finish_run(client, first["run_id"])
                second_status = await finish_run(client, second["run_id"])
                assert first_status["state"] == second_status["state"] == "succeeded"

                missing = scratch / "missing_mesh.json"
                missing.write_bytes((ROOT / EXAMPLE).read_bytes())
                reply = await client.call_tool("fem_start", {"case_path": str(missing)})
                assert not reply.is_error, reply.content
                failed = await finish_run(client, reply.structured_content["run_id"])
                assert failed["state"] == "failed" and failed["exit_code"] == 1, failed
                assert "ERROR" in Path(failed["log_path"]).read_text(encoding="utf-8")
                assert "pvd_path" not in failed
                reply = await client.call_tool("fem_status", {"run_id": "../other"})
                assert reply.is_error

            original_solver = solver.read_text(encoding="utf-8")
            solver.write_text(
                f"#!{sys.executable}\n"
                "import os, signal, time\n"
                "from pathlib import Path\n"
                "signal.signal(signal.SIGTERM, signal.SIG_IGN)\n"
                "Path('solver.ready').write_text(str(os.getpid()))\n"
                "time.sleep(10)\n",
                encoding="utf-8",
            )
            async with client_for(runs, solver) as client:
                reply = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert not reply.is_error, reply.content
                run_id = reply.structured_content["run_id"]

            ready = runs / run_id / "solver.ready"
            for _ in range(50):
                if ready.is_file() and ready.stat().st_size:
                    break
                await asyncio.sleep(0.1)
            pid = int(ready.read_text())
            async with client_for(runs, solver) as client:
                replies = await asyncio.gather(*(
                    client.call_tool("fem_stop", {"run_id": run_id}) for _ in range(2)
                ))
                for reply in replies:
                    assert not reply.is_error, reply.content
                    stopped = reply.structured_content
                    assert stopped["state"] == "cancelled" and stopped["exit_code"] == -signal.SIGKILL, stopped
                    assert "pvd_path" not in stopped and "csv_path" not in stopped, stopped
                    assert "Run stopped by user" in Path(stopped["log_path"]).read_text(encoding="utf-8")
                assert not Path(f"/proc/{pid}").exists()
                assert await finish_run(client, run_id) == stopped

                solver.write_text(original_solver, encoding="utf-8")
                reply = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert not reply.is_error, reply.content
                assert (await finish_run(client, reply.structured_content["run_id"]))["state"] == "succeeded"
        finally:
            gate.touch()
    print("MCP stdio: success, failure, busy, reconnect, cancellation and restart passed")


async def check_glm(api_key: str, model: str) -> None:
    # Only the public example, tool signatures and local result metadata go to Z.AI.
    with TemporaryDirectory(prefix="fem-mcp-glm-") as temp:
        async with client_for(Path(temp)) as mcp, httpx.AsyncClient(timeout=45) as http:
            tools = [
                {"type": "function", "function": {"name": tool.name,
                 "description": tool.description, "parameters": tool.input_schema}}
                for tool in (await mcp.list_tools()).tools
            ]
            messages = [{"role": "user", "content": (
                f"Запусти локальный FEM-расчёт из {EXAMPLE}. "
                "Узнай статус по полученному run_id и сообщи точный путь к PVD."
            )}]
            called = []
            result = {}
            for _ in range(8):
                response = await http.post(
                    "https://api.z.ai/api/paas/v4/chat/completions",
                    headers={"Authorization": f"Bearer {api_key}"},
                    json={
                        "model": model, "messages": messages, "tools": tools, "tool_choice": "auto",
                        "thinking": {"type": "disabled"}, "temperature": 0.1, "max_tokens": 500,
                    },
                )
                if response.is_error:
                    error = response.json().get("error", {})
                    raise RuntimeError(f"Z.AI HTTP {response.status_code}, code {error.get('code', 'unknown')}")
                message = response.json()["choices"][0]["message"]
                calls = message.get("tool_calls") or []
                if not calls:
                    assert called[:2] == ["fem_start", "fem_status"], called
                    assert result["state"] == "succeeded", result
                    assert result["pvd_path"] in (message.get("content") or ""), message.get("content")
                    print(f"{model}: {' -> '.join(called)}, succeeded; final answer included the PVD path")
                    return
                messages.append({"role": "assistant", "content": message.get("content") or "", "tool_calls": calls})
                for call in calls:
                    name = call["function"]["name"]
                    args = json.loads(call["function"]["arguments"])
                    if not called:
                        assert name == "fem_start" and args == {"case_path": EXAMPLE}, (name, args)
                    else:
                        assert name == "fem_status" and args == {"run_id": result["run_id"]}, (name, args)
                        await asyncio.sleep(0.1)
                    reply = await mcp.call_tool(name, args)
                    assert not reply.is_error, reply.content
                    result = reply.structured_content
                    called.append(name)
                    messages.append({"role": "tool", "tool_call_id": call["id"],
                                     "content": json.dumps(result)})
            raise RuntimeError(f"{model} exceeded the test's tool-call limit: {called}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--glm", metavar="MODEL")
    args = parser.parse_args()
    if args.glm:
        asyncio.run(check_glm(os.getenv("ZAI_API_KEY") or getpass("Z.AI API key: "), args.glm))
    else:
        asyncio.run(check_local())
