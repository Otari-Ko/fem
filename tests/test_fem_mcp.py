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
        if state["state"] != "running":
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
                assert {tool.name for tool in (await client.list_tools()).tools} == {"fem_start", "fem_status"}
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

                reply = await client.call_tool("fem_start", {"case_path": EXAMPLE})
                assert not reply.is_error, reply.content
                small = await finish_run(client, reply.structured_content["run_id"])
                assert small["state"] == "succeeded" and "csv_path" not in small, small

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
        finally:
            gate.touch()
    print("MCP stdio: success with and without probes, solver failure, invalid ID, busy and reconnect passed")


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
