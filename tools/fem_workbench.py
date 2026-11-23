# /// script
# requires-python = ">=3.10"
# dependencies = ["gmsh==4.15.2", "mcp==2.3.0", "httpx>=0.28,<1"]
# ///

import asyncio
from contextlib import contextmanager
import fcntl
import json
import math
import os
from pathlib import Path
import sys
from typing import Any
from uuid import uuid4
from xml.etree import ElementTree as ET

import gmsh
import httpx
from mcp.client import Client
from mcp.client.stdio import StdioServerParameters
from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError

sys.dont_write_bytecode = True
from fem_mcp import PROJECT, fem_start, fem_status


WORKSPACE = (PROJECT / os.environ.get("FEM_WORKBENCH_DIR", "build/fem_workbench")).resolve()
FACES = ("xmin", "xmax", "ymin", "ymax", "bottom", "top")
FIELDS = ("CauchyMises", "CauchyStress", "Displacement", "MeanOdqvist")


def write_json(path: Path, value: dict) -> None:
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


@contextmanager
def project_state():
    WORKSPACE.mkdir(parents=True, exist_ok=True)
    with (WORKSPACE / ".case.lock").open("ab") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        path = WORKSPACE / "state.json"
        state = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
        yield state


def require_idle(state: dict) -> None:
    if state.get("run") and fem_status(state["run"]["run_id"])["state"] == "running":
        raise ToolError("Дождитесь завершения текущего расчёта.")


def write_preview(path: Path, surface_tags: dict[str, int]) -> None:
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    index = {tag: i for i, tag in enumerate(node_tags)}
    connectivity, face_ids = [], []
    for face, tag in surface_tags.items():
        types, elements, nodes = gmsh.model.mesh.getElements(2, tag)
        if list(types) != [3]:
            raise ToolError("Поверхность должна состоять из Quad4.")
        connectivity.extend(index[node] for node in nodes[0])
        face_ids.extend([FACES.index(face) + 1] * len(elements[0]))

    root = ET.Element("VTKFile", type="PolyData", version="0.1", byte_order="LittleEndian")
    piece = ET.SubElement(ET.SubElement(root, "PolyData"), "Piece",
                          NumberOfPoints=str(len(node_tags)), NumberOfPolys=str(len(face_ids)),
                          NumberOfVerts="0", NumberOfLines="0", NumberOfStrips="0")
    cells = ET.SubElement(piece, "CellData")
    ET.SubElement(cells, "DataArray", Name="fem_face", type="Int32", format="ascii").text = " ".join(map(str, face_ids))
    points = ET.SubElement(piece, "Points")
    ET.SubElement(points, "DataArray", type="Float64", NumberOfComponents="3", format="ascii").text = " ".join(map(str, coords))
    polys = ET.SubElement(piece, "Polys")
    ET.SubElement(polys, "DataArray", Name="connectivity", type="Int32", format="ascii").text = " ".join(map(str, connectivity))
    ET.SubElement(polys, "DataArray", Name="offsets", type="Int32", format="ascii").text = " ".join(map(str, range(4, 4 * len(face_ids) + 1, 4)))
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


def mesh_build(divisions: int = 10, size_mm: float = 1.0) -> dict[str, Any]:
    """Build a structured cubic Hex8 mesh in the current FEM project. For the standard case use divisions=10 and size_mm=1. The result lists the faces available for boundary conditions."""
    if not 1 <= divisions <= 20 or not math.isfinite(size_mm) or not 0.1 <= size_mm <= 10:
        raise ToolError("Размер куба должен быть 0,1–10 мм, число делений — 1–20.")
    with project_state() as state:
        require_idle(state)
        directory = WORKSPACE / "meshes" / uuid4().hex
        directory.mkdir(parents=True)
        mesh_path = directory / "cube.msh"
        preview_path = directory / "cube.vtp"
        gmsh.initialize(readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.add("fem_cube")
            geo = gmsh.model.geo
            corners = [geo.addPoint(x, y, 0) for x, y in
                       ((0, 0), (size_mm, 0), (size_mm, size_mm), (0, size_mm))]
            edges = [geo.addLine(corners[i], corners[(i + 1) % 4]) for i in range(4)]
            bottom = geo.addPlaneSurface([geo.addCurveLoop(edges)])
            for edge in edges:
                geo.mesh.setTransfiniteCurve(edge, divisions + 1)
            geo.mesh.setTransfiniteSurface(bottom)
            geo.mesh.setRecombine(2, bottom)
            extruded = geo.extrude([(2, bottom)], 0, 0, size_mm, numElements=[divisions], recombine=True)
            volume = next(tag for dim, tag in extruded if dim == 3)
            geo.synchronize()

            surfaces = {}
            for _, entity in gmsh.model.getBoundary([(3, volume)], oriented=False):
                bounds = gmsh.model.getBoundingBox(2, entity)
                axis = min(range(3), key=lambda k: bounds[k + 3] - bounds[k])
                side = int(bounds[axis] > size_mm / 2)
                name = FACES[2 * axis + side]
                surfaces[name] = entity
                gmsh.model.addPhysicalGroup(2, [entity], name=name)
            if set(surfaces) != set(FACES):
                raise ToolError("Gmsh не распознал шесть граней куба.")
            gmsh.model.addPhysicalGroup(3, [volume], name="body")
            gmsh.model.mesh.generate(3)
            kinds, elements, _ = gmsh.model.mesh.getElements(3)
            node_count = len(gmsh.model.mesh.getNodes()[0])
            if list(kinds) != [5] or len(elements[0]) != divisions ** 3 or node_count != (divisions + 1) ** 3:
                raise ToolError("Gmsh вернул сетку, отличную от ожидаемой Hex8.")
            gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
            gmsh.option.setNumber("Mesh.Binary", 0)
            gmsh.write(str(mesh_path))
            write_preview(preview_path, surfaces)
        finally:
            gmsh.finalize()

        mesh = {"size_mm": size_mm, "divisions": divisions, "nodes": node_count,
                "elements": divisions ** 3, "faces": list(FACES),
                "msh_path": str(mesh_path), "preview_path": str(preview_path)}
        write_json(WORKSPACE / "state.json", {"mesh": mesh, "boundary": {}})
        return mesh


def case_boundary(face: str, kind: str, value_mm: float = 0.02) -> dict[str, Any]:
    """Set one boundary condition on a named cube face. kind is 'fixed' or 'move_x'; value_mm is final displacement for move_x. For simple shear use bottom/fixed and top/move_x. The two faces must be opposite."""
    if face not in FACES or kind not in {"fixed", "move_x"} or not math.isfinite(value_mm):
        raise ToolError("Укажите грань, тип fixed или move_x и конечное перемещение.")
    with project_state() as state:
        require_idle(state)
        if not state.get("mesh"):
            raise ToolError("Сначала постройте сетку.")
        boundary = state["boundary"]
        other = boundary.get("move_x" if kind == "fixed" else "fixed")
        if other and FACES.index(face) != (FACES.index(other["face"]) ^ 1):
            raise ToolError("Для этой постановки выберите две противоположные грани.")
        boundary[kind] = {"face": face, "value_mm": value_mm if kind == "move_x" else 0}
        state.pop("case_path", None)
        state.pop("run", None)
        state.pop("view", None)
        write_json(WORKSPACE / "state.json", state)
        return boundary


def prepare_case(state: dict) -> Path:
    boundary = state.get("boundary", {})
    if not {"fixed", "move_x"} <= boundary.keys():
        raise ToolError("Назначьте закрепление и перемещение двум противоположным граням.")
    mesh = state["mesh"]
    fixed, moved = boundary["fixed"]["face"], boundary["move_x"]["face"]
    config = json.loads((PROJECT / "examples/crystal_plasticity_single/shear.json").read_text(encoding="utf-8"))
    config["mesh"]["path"] = mesh["msh_path"]
    conditions = config["boundary_conditions"]["boundary"]
    conditions[0]["group"] = fixed
    conditions[1]["group"] = moved
    conditions[2].update(group=moved, value=boundary["move_x"]["value_mm"])
    dt = min(5e-9, 5e-8 * mesh["size_mm"] / mesh["divisions"])
    config["time"]["dt"] = dt
    stride = max(1, math.ceil(config["time"]["t_end"] / dt) // 10)
    config["output"].update(directory=".", every_n_steps=stride)
    config["probes"] = {"csv": "probes.csv", "every_n_steps": stride, "fields": [
        {"type": "displacement", "name": "u_top_x", "node_set": moved, "component": 0},
        {"type": "reaction", "name": "F_top_x", "node_set": moved, "component": 0},
        {"type": "reaction", "name": "F_bottom_x", "node_set": fixed, "component": 0},
    ]}
    path = WORKSPACE / "cases" / f"{uuid4().hex}.json"
    path.parent.mkdir(exist_ok=True)
    write_json(path, config)
    return path


def case_prepare() -> dict[str, Any]:
    """Validate the two assigned boundary conditions and save the FEM JSON for review."""
    with project_state() as state:
        require_idle(state)
        path = prepare_case(state)
        state["case_path"] = str(path)
        write_json(WORKSPACE / "state.json", state)
        return {"case_path": str(path)}


def case_run() -> dict[str, Any]:
    """Prepare the JSON for the current cube and start the FEM calculation. Save the returned run_id, then call case_status until it succeeds before calling case_show."""
    with project_state() as state:
        require_idle(state)
        path = Path(state["case_path"]) if "case_path" in state else prepare_case(state)
        run = fem_start(str(path))
        state.update(case_path=str(path), run=run)
        state.pop("view", None)
        write_json(WORKSPACE / "state.json", state)
        return run


def case_status(run_id: str) -> dict[str, Any]:
    """Get current status and result paths for a FEM run. Pass the exact run_id returned by case_run."""
    return fem_status(run_id)


def case_show(run_id: str, field: str = "CauchyMises") -> dict[str, Any]:
    """Show a succeeded FEM run in the current ParaView window. Available fields are CauchyMises, CauchyStress, Displacement and MeanOdqvist."""
    if field not in FIELDS:
        raise ToolError("Выберите доступное поле: " + ", ".join(FIELDS))
    with project_state() as state:
        if state.get("run", {}).get("run_id") != run_id:
            raise ToolError("Выберите последний прогон открытого случая.")
        status = fem_status(run_id)
        if status["state"] != "succeeded":
            raise ToolError("Результат можно открыть после успешного завершения расчёта.")
        state["view"] = {"run_id": run_id, "path": status["pvd_path"], "field": field}
        write_json(WORKSPACE / "state.json", state)
        return state["view"]


def case_inspect() -> dict[str, Any]:
    """Read the current case, generated mesh, boundary conditions and last run. Use the face names listed by the mesh."""
    with project_state() as state:
        return state


OPERATIONS = {fn.__name__: fn for fn in
              (mesh_build, case_boundary, case_prepare, case_run, case_status, case_show, case_inspect)}


def serve() -> None:
    server = MCPServer("fem_workbench")
    for fn in OPERATIONS.values():
        server.tool(structured_output=True)(fn)
    server.run(transport="stdio")


def send_event(kind: str, message: str, **fields) -> None:
    print(json.dumps({"event": kind, "message": message, **fields}, ensure_ascii=False), flush=True)


async def completion(http: httpx.AsyncClient, key: str, messages: list, tools: list) -> dict:
    delays = (12, 24, 45, 60)
    for attempt in range(len(delays) + 1):
        try:
            reply = await http.post("https://api.z.ai/api/paas/v4/chat/completions",
                                    headers={"Authorization": f"Bearer {key}"}, json={
                "model": "glm-4.5-flash", "messages": messages, "tools": tools, "tool_choice": "auto",
                "thinking": {"type": "disabled"}, "temperature": 0.1, "max_tokens": 1200,
            })
        except httpx.TransportError:
            if attempt == len(delays):
                raise ToolError("Не удалось связаться с Z.AI.") from None
            delay = delays[attempt]
        else:
            if reply.is_success:
                return reply.json()["choices"][0]["message"]
            if attempt == len(delays) or reply.status_code not in {429, 500, 502, 503, 504}:
                raise ToolError(f"Ошибка API Z.AI: HTTP {reply.status_code}.")
            retry_after = reply.headers.get("Retry-After", "")
            delay = max(delays[attempt], min(120, int(retry_after))) if retry_after.isdigit() else delays[attempt]
        send_event("notice", f"Запрос к Z.AI будет повторён через {delay} с.")
        await asyncio.sleep(delay)


async def chat(request: dict) -> None:
    key = os.getenv("ZAI_API_KEY")
    if not key:
        raise ToolError("Укажите ключ Z.AI в панели GLM или переменную ZAI_API_KEY.")
    params = StdioServerParameters(command=sys.executable, args=[str(Path(__file__).resolve())],
                                    env={name: os.environ[name] for name in
                                         ("FEM_WORKBENCH_DIR", "FEM_MCP_RUNS", "FEM_MCP_SOLVER") if name in os.environ})
    messages = [{"role": "system", "content": (
        "Ты работаешь с открытым локальным проектом FEM и отвечаешь по-русски. "
        "Изменяй проект через MCP по запросу пользователя. Стандартный расчёт: куб 1 мм, 10 делений, "
        "bottom fixed, top move_x 0.02 мм. Если попросили весь цикл, вызови mesh_build, "
        "назначь оба ГУ через case_boundary, затем вызови case_run один раз. "
        "case_run сам сохраняет JSON. Вызывай case_prepare, если просят отдельно проверить постановку. "
        "Передавай полученный run_id в case_status до succeeded или failed. После succeeded вызови "
        "case_show с тем же run_id, если пользователь просит показать результат. Укажи итог и ссылки на файлы."
    )}, *request.get("history", [])[-12:], {"role": "user", "content": request["prompt"]}]
    async with Client(params, read_timeout_seconds=45) as client, httpx.AsyncClient(timeout=90) as http:
        tools = [{"type": "function", "function": {"name": tool.name, "description": tool.description,
                  "parameters": tool.input_schema}} for tool in (await client.list_tools()).tools]
        for _ in range(30):
            try:
                message = await completion(http, key, messages, tools)
            except (ToolError, ValueError, KeyError) as error:
                send_event("error", str(error))
                return
            calls = message.get("tool_calls") or []
            content = message.get("content") or ""
            if not calls:
                send_event("answer", content)
                return
            messages.append({"role": "assistant", "content": content, "tool_calls": calls})
            for call in calls:
                name = call["function"]["name"]
                args = json.loads(call["function"]["arguments"])
                result = await client.call_tool(name, args)
                payload = {"error": result.content[0].text} if result.is_error else result.structured_content
                send_event("tool", name, result=payload)
                messages.append({"role": "tool", "tool_call_id": call["id"],
                                 "content": json.dumps(payload, ensure_ascii=False)})
                if name == "case_status" and payload.get("state") == "running":
                    await asyncio.sleep(2)
        send_event("error", "GLM исчерпала число вызовов инструментов.")


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["--call"]:
            operation, args = sys.argv[2:]
            send_event("result", "", result=OPERATIONS[operation](**json.loads(args)))
        elif sys.argv[1:2] == ["--chat"]:
            asyncio.run(chat(json.load(sys.stdin)))
        else:
            serve()
    except (ToolError, ValueError, KeyError, OSError, RuntimeError, httpx.HTTPError) as error:
        send_event("error", str(error))
        sys.exit(1)
