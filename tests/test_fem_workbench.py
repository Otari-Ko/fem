# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==2.3.0"]
# ///

import asyncio
import csv
import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from mcp.client import Client
from mcp.client.stdio import StdioServerParameters


ROOT = Path(__file__).resolve().parents[1]


async def check_workbench() -> None:
    with TemporaryDirectory(prefix="fem-workbench-test-") as temp:
        scratch = Path(temp)
        params = StdioServerParameters(
            command=shutil.which("uv"),
            args=["run", "--script", str(ROOT / "tools/fem_workbench.py")],
            env={"FEM_WORKBENCH_DIR": str(scratch / "case"), "FEM_MCP_RUNS": str(scratch / "runs")},
        )
        async with Client(params, read_timeout_seconds=45) as client:
            async def tool(name, **args):
                reply = await client.call_tool(name, args)
                assert not reply.is_error, reply.content
                return reply.structured_content

            mesh = await tool("mesh_build", divisions=10, size_mm=1)
            assert (mesh["elements"], mesh["nodes"]) == (1000, 1331)
            assert Path(mesh["msh_path"]).read_text().splitlines()[1] == "4.1 0 8"
            cells = ElementTree.parse(mesh["preview_path"]).find(".//CellData/DataArray")
            face_ids = [int(value) for value in cells.text.split()]
            assert len(face_ids) == 600 and set(face_ids) == set(range(1, 7))

            await tool("case_boundary", face="bottom", kind="fixed")
            wrong = await client.call_tool("case_boundary", {"face": "xmin", "kind": "move_x"})
            assert wrong.is_error and "противоположные" in wrong.content[0].text
            await tool("case_boundary", face="top", kind="move_x", value_mm=0.02)
            prepared = await tool("case_prepare")
            config = json.loads(Path(prepared["case_path"]).read_text())
            assert config["boundary_conditions"]["boundary"][2]["group"] == "top"
            run = await tool("case_run")
            for _ in range(120):
                status = await tool("case_status", run_id=run["run_id"])
                if status["state"] != "running":
                    break
                await asyncio.sleep(0.25)
            assert status["state"] == "succeeded", status
            pvd = Path(status["pvd_path"])
            frames = ElementTree.parse(pvd).findall(".//DataSet")
            assert len(frames) == 11 and all((pvd.parent / item.attrib["file"]).stat().st_size for item in frames)
            with Path(status["csv_path"]).open(newline="") as stream:
                probes = list(csv.DictReader(stream))
            assert len(probes) == 11 and probes[-1]["step"] == "400"
            assert math.isclose(float(probes[-1]["u_top_x"]), 0.02)
            assert "done in" in Path(run["log_path"]).read_text()

            view = await tool("case_show", run_id=run["run_id"], field="CauchyMises")
            state = json.loads((scratch / "case/state.json").read_text())
            assert state["view"] == view and view["path"] == str(pvd)
            assert (await tool("case_inspect"))["run"]["run_id"] == run["run_id"]
    print("Workbench over MCP: 1000 Hex8, 6 pickable faces, boundary validation, 11 frames, CSV and active view")


if __name__ == "__main__":
    asyncio.run(check_workbench())
