# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3", "pyyaml==6.0.3"]
# ///

"""Replay live Workbench chat and check project state and solver artifacts."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import secrets
import sys
from threading import Thread
import time
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import gmsh
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'backend'))
from agent import read_chat
from mesh import gmsh_model
from project import create_project, load_settings, project_state, read_json, replace_input, save_case, write_json
from server import AGENT_PROTOCOL, Service


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def fixture(project, kind):
    create_project(str(project.parent), project.name)
    if kind == 'legacy':
        replace_input(project, 'cube', {'size': 1, 'divisions': 6})
        state = project_state(project)
        state['case']['boundary_conditions']['boundary'] = [
            {'kind': 'dirichlet', 'group': 'xmin', 'fix': ['x'], 'value': 0}]
        save_case(project, state['case'], state['revision'])
    elif kind == 'patch':
        replace_input(project, 'prepare_voxel_shear_patch',
                      {'size': 1, 'divisions': 5, 'revision': 0, 'after_layers': [1, 4], 'layer_axis': 'x'})
    elif kind == 'cad':
        replace_input(project, 'generate_cad_mesh', {
            'mesh_size': 0.6, 'steps': [
                {'op': 'box', 'id': 'block', 'origin': [0, 0, 0], 'size': [3, 2, 1]},
                {'op': 'cylinder', 'id': 'hole', 'origin': [0.8, 1, -0.5], 'vector': [0, 0, 2], 'radius': 0.25},
                {'op': 'cut', 'id': 'part', 'body': 'block', 'tools': ['hole']}],
            'groups': [{'kind': 'cylinder', 'name': 'bore', 'center': [0.8, 1], 'axis': 'z', 'radius': 0.25}]})


def mesh_content(file):
    with gmsh_model(file):
        mesh = gmsh.model.mesh
        tags, xyz, _ = mesh.getNodes()
        coordinates = dict(zip(map(int, tags), map(tuple, xyz.reshape(-1, 3))))
        element_tags, cells = mesh.getElementsByType(5)
        cells = dict(zip(map(int, element_tags), map(tuple, cells.reshape(-1, 8))))
        groups = {dim: {} for dim in (2, 3)}
        for dim, tag in gmsh.model.getPhysicalGroups(2) + gmsh.model.getPhysicalGroups(3):
            entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
            if dim == 2:
                members = set(map(int, mesh.getNodesForPhysicalGroup(dim, tag)[0]))
            else:
                members = {int(cell) for entity in entities for cell in mesh.getElementsByType(5, int(entity))[0]}
            groups[dim][gmsh.model.getPhysicalName(dim, tag)] = members
        require(set(mesh.getElementTypes(3)) == {5}, 'В объёме есть элементы другого типа')
    return coordinates, cells, groups


def check_grid(project, before, state, spec):
    file = project / state['mesh']
    coordinates, cells, groups = mesh_content(file)
    div, side = spec['grid']
    edge = side / div
    xyz = np.asarray(list(coordinates.values()))
    require(len(xyz) == (div + 1)**3 and len(cells) == div**3, 'Неверное количество узлов или Hex8')
    grid = np.rint(xyz / edge)
    require(np.allclose(xyz, grid * edge, rtol=0, atol=1e-10)
            and np.allclose([xyz.min(axis=0), xyz.max(axis=0)], [[0]*3, [side]*3])
            and len(set(map(tuple, grid))) == len(xyz), 'Координаты не образуют требуемую регулярную сетку')
    vertices = {tag: np.array([coordinates[node] for node in conn]) for tag, conn in cells.items()}
    require(np.allclose(np.ptp(list(vertices.values()), axis=1), edge, rtol=0, atol=1e-10), 'Неверные рёбра Hex8')
    if 'bands' in spec:
        axis, *cuts = spec['bands']
        direction = 'xyz'.index(axis)
        groups_in_order = sorted(groups[3], key=lambda name: min(vertices[tag][:, direction].min() for tag in groups[3][name]))
        for name, lo, hi in zip(groups_in_order, [0, *cuts], [*cuts, div], strict=True):
            want = {tag for tag, pos in vertices.items() if lo*edge < pos[:, direction].mean() < hi*edge}
            require(groups[3][name] == want, f'Неверные ячейки в полосе {name}')
    else:
        groups_in_order = sorted(groups[3])
    counts = [len(groups[3][name]) for name in groups_in_order]
    require(counts == spec['band_counts'] and set.union(*groups[3].values()) == cells.keys(), 'Неверный состав объёмных групп')
    if 'angles' in spec:
        axis, *angles = spec['angles']
        for name, angle in zip(groups_in_order, angles, strict=True):
            orientation = state['case']['materials'][name].get('orientation', {})
            p1, p, p2 = np.rad2deg(orientation.get('angles', [0, 0, 0]))
            actual = (p1, p, p2) if axis == 'x' else (p1+p2, p, 0)
            expected = (0, angle, 0) if axis == 'x' else (angle, 0, 0)
            require(np.allclose(actual, expected, rtol=0, atol=1e-5), f'Неверные углы в {name}: {actual}')
    if spec.get('same_cells'):
        old_xyz, old_cells, old_groups = mesh_content(project / before['mesh'])
        require(old_xyz == coordinates and old_cells == cells and old_groups[2] == groups[2], 'Изменились узлы, ячейки или грани')
    if spec.get('patch_bc') or spec.get('patch_runs'):
        faces = [('left',0,0), ('right',0,side), ('ymin',1,0), ('ymax',1,side), ('zmin',2,0), ('zmax',2,side)]
        for group, axis, plane in faces:
            wanted = {node for node, pos in coordinates.items() if abs(pos[axis]-plane) < 1e-10}
            require(groups[2].get(group) == wanted, f'Неверная геометрия грани {group}')
        exterior = set.union(*(groups[2][name] for name, _, _ in faces))
        conditions = state['case']['boundary_conditions']['boundary']
        for components in (['x'], ['y', 'z']):
            covered = set()
            for bc in conditions:
                if bc.get('kind') != 'dirichlet' or bc.get('fix') != components:
                    continue
                if components == ['x']:
                    require(abs(bc['value'] - 0.02*side) < 1e-12 and bc.get('amplitude') == 'shear'
                            and bc.get('coordinate_scale') == {'axis':'y', 'origin':0, 'length':side},
                            'Неверная амплитуда или координатный закон сдвига')
                else:
                    require(bc['value'] == 0, 'Поперечные перемещения границы должны быть нулевыми')
                covered.update(groups[2][bc['group']])
            require(covered == exterior, f'Неверный набор узлов с ГУ по {components}')
    return {'nodes': len(xyz), 'elements': len(cells), 'edge': edge, 'bands': counts}


def array(piece, xpath, components):
    return np.fromstring(piece.find(xpath).text, sep=' ').reshape(-1, components)


def check_patch_runs(directories, spec):
    reports = []
    for run, mode in zip(directories, spec['patch_runs'], strict=True):
        status = read_json(run / 'status.json')
        require(status['state'] == 'succeeded', f'Решатель {run.name} не завершился успешно')
        case = read_json(run / 'case.json')
        pvd = run / Path(status['pvd_path']).name
        frames = ET.parse(pvd).findall('./Collection/DataSet')
        require(bool(frames) and all((run / frame.get('file')).is_file() for frame in frames), 'Неполная серия VTU')
        require(abs(float(frames[-1].get('timestep')) - 1.3) < 1e-9, 'Полная нагрузка или последний кадр отсутствует')
        initial = ET.parse(run / frames[0].get('file')).find('./UnstructuredGrid/Piece')
        final = ET.parse(run / frames[-1].get('file')).find('./UnstructuredGrid/Piece')
        xyz = array(initial, './Points/DataArray', 3)
        u = array(final, './PointData/DataArray[@Name="Displacement"]', 3)
        side = spec['grid'][1]
        exterior = (np.isclose(xyz, 0) | np.isclose(xyz, side)).any(axis=1)
        expected = np.column_stack((0.02 * xyz[:,1], np.zeros((len(xyz),2))))
        error = float(abs(u-expected)[exterior].max())
        require(error < 1e-8, f'Ошибка конечного ГУ на границе {error:g}')
        stress = array(final, './CellData/DataArray[@Name="CauchyStress"]', 6)
        ids = array(final, './CellData/DataArray[@Name="region_id"]', 1)[:, 0]
        expected_counts = spec['band_counts']
        require(np.isfinite(stress).all() and len(stress) == sum(expected_counts), 'Неполное или нечисловое поле напряжений')
        _, counts = np.unique(ids, return_counts=True)
        require(sorted(counts.tolist()) == sorted(expected_counts), 'В VTU неверные подобласти')
        spread = float(np.ptp(stress, axis=0).max() / abs(stress.mean(axis=0)).max())
        mean_xy = float(stress[:,3].mean())
        require(abs(mean_xy) > 1, 'Сдвиговое напряжение отсутствует')
        if mode == 'control':
            require(spread <= 0.001 and abs(mean_xy - 200.572523) < 0.2, f'Патч не прошёл, размах {spread:g}, XY {mean_xy:g}')
        else:
            means = [float(stress[ids == region,3].mean()) for region in sorted(set(ids))]
            require(np.ptp(means) > 1, 'Разные ориентации не дали отличающихся откликов')
        csv = run / Path(status['csv_path']).name
        require(csv.is_file() and all(name in csv.read_text().splitlines()[0] for name in ('F_left_x', 'F_right_x')), 'Нет проб на боковых гранях')
        mesh = (run / case['mesh']['path']).resolve()
        reports.append({'id': run.name, 'mode': mode, 'pvd': str(pvd), 'relative_spread': spread, 'mean_xy': mean_xy,
                        'mesh_sha256': hashlib.sha256(mesh.read_bytes()).hexdigest(), 'max_boundary_error': error})
    require(len({report['mesh_sha256'] for report in reports}) == 1, 'Контроль и RVE выполнены на разных сетках')
    return reports


def request(service, action, project, **args):
    payload = json.dumps({'action': action, 'args': {'project': str(project), **args}}).encode()
    req = Request(service.endpoint, data=payload, headers={'Authorization': 'Bearer ' + service.token,
                                                           'Content-Type': 'application/json'})
    with urlopen(req, timeout=30) as reply:
        return json.load(reply)['result']


def run_one(service, root, scenario):
    project = root / scenario['id']
    start = time.monotonic()
    result = {'id': scenario['id'], 'title': scenario['title'], 'project': str(project), 'turns': []}
    try:
        fixture(project, scenario['fixture'])
        for spec in scenario['turns']:
            initial = project_state(project)
            initial_messages = len(read_chat(project)['items'])
            initial_runs = set((project / 'runs').glob('*/run.log'))
            t = time.monotonic()
            request(service, 'send_chat', project, prompt=spec['prompt'])
            while read_chat(project)['active']:
                if time.monotonic() - t > 460:
                    raise TimeoutError('Лимит ожидания тестового клиента')
                time.sleep(0.5)
            items = read_chat(project)['items'][initial_messages:]
            actions = [item['title'].removeprefix('mcp__project__') for item in items if item['kind'] == 'tool']
            errors = [item['text'] for item in items if item['kind'] == 'error' or item.get('error')]
            answer = next((item['text'] for item in reversed(items) if item['kind'] == 'assistant'), '')
            row = {'seconds': round(time.monotonic()-t, 1), 'actions': actions, 'tool_errors': errors, 'answer': answer}
            result['turns'].append(row)
            current = project_state(project)
            new_runs = sorted((log.parent for log in set((project / 'runs').glob('*/run.log')) - initial_runs),
                              key=lambda run: (run / 'meta.json').stat().st_mtime)
            require(bool(answer), 'Нет итогового ответа модели')
            require(not any(item['kind']=='error' for item in items), 'Ошибка чата: ' + ' | '.join(errors))
            require(not errors or spec.get('unchanged') and all('конфликт' in error.lower() or 'несовмест' in error.lower()
                                                               for error in errors), 'Неожиданная ошибка MCP: ' + ' | '.join(errors))
            require(set(spec.get('require', [])) <= set(actions), f'Пропущен обязательный инструмент: {spec.get("require")}')
            require(not set(spec.get('forbid', [])) & set(actions), f'Вызван запрещённый для сценария инструмент: {actions}')
            require(len(new_runs) == len(spec.get('patch_runs', [])), f'Неверное число расчётов: {len(new_runs)}')
            for terms in spec.get('answer_terms', []):
                require(any(term in answer.lower() for term in terms), f'В ответе нет объяснения: {terms}')
            if spec.get('unchanged'):
                require(initial == current, 'Состояние изменилось после недопустимой правки')
            if spec.get('same_mesh'):
                require(initial['mesh'] == current['mesh'], 'Активная сетка подменена')
            if spec.get('same_bc'):
                require(initial['case']['boundary_conditions'] == current['case']['boundary_conditions'], 'Исходные ГУ изменены')
            if 'boundary' in spec:
                require(current['case']['boundary_conditions']['boundary'] == spec['boundary'], 'Сохранены неверные ГУ')
            if 'grid' in spec:
                row['mesh'] = check_grid(project, initial, current, spec)
            if spec.get('cad'):
                mesh = project / current['mesh']
                brep = mesh.parent/'geometry.brep'
                require(brep.is_file(), 'Нет сохранённого BREP')
                coordinates, _, groups = mesh_content(mesh)
                require('bore' in groups[2], 'Нет группы bore')
                bore = np.asarray([coordinates[node] for node in groups[2]['bore']])
                require(np.allclose(np.linalg.norm(bore[:, :2] - [0.8, 1], axis=1), 0.25, atol=1e-6)
                        and np.allclose([bore[:, 2].min(), bore[:, 2].max()], [0, 1]), 'Неверная ось или радиус bore')
                with gmsh_model(brep):
                    volumes = gmsh.model.getEntities(3)
                    require(len(volumes) == 1, 'CAD должен содержать одно тело')
                    require(np.allclose(gmsh.model.occ.getBoundingBox(*volumes[0]), [0, 0, 0, 3, 2, 1], atol=1e-6),
                            'Неверные габариты CAD')
                    require(abs(gmsh.model.occ.getMass(*volumes[0]) - (6 - np.pi * 0.25**2)) < 1e-6,
                            'Объём CAD не соответствует сквозному отверстию')
            if new_runs:
                analyzed = [match[1] for item in items
                            if item['kind'] == 'result' and item['title'] == 'mcp__project__analyze_voxel_shear_patch'
                            if (match := re.search(r'"run_id"\s*:\s*"([a-f0-9]{32})"', item['text']))]
                require(analyzed == [run.name for run in new_runs], 'Проверены не те прогоны или пропущен анализ')
                row['runs'] = check_patch_runs(new_runs, spec)
            if current['mesh']:
                check = request(service, 'validate', project)
                require(check['valid'], f'Невалидная постановка: {check["issues"]}')
        result['status'] = 'passed'
    except (AssertionError, KeyError, ValueError, OSError) as exc:
        result.update(status='failed', problem=str(exc))
    result['seconds'] = round(time.monotonic()-start,1)
    write_json(root / f'{scenario["id"]}.json', result)
    print(f'{result["id"]} {result["status"]:<6} {result["seconds"]:5.1f}s {result["title"]} {result.get("problem", "")}', flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New directory for independent projects and JSON evidence')
    parser.add_argument('--ids', nargs='+', help='Scenario IDs to run, for example 01 07')
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    catalog = read_json(HERE / 'scenarios.json')
    cases = [case for case in catalog if not args.ids or case['id'] in args.ids]
    if not cases or args.ids and set(args.ids) != {case['id'] for case in cases}:
        parser.error('unknown scenario ID')
    root = args.output.resolve()
    root.mkdir(mode=0o700, parents=True)
    settings = load_settings()
    print(f'Workbench protocol {AGENT_PROTOCOL}, {settings["model"]}, projects in {root}', flush=True)
    with Service(secrets.token_urlsafe(24)) as service:
        Thread(target=service.serve_forever, daemon=True).start()
        with ThreadPoolExecutor(max_workers=args.jobs) as executor:
            results = list(executor.map(lambda scenario: run_one(service, root, scenario), cases))
        service.shutdown()
    write_json(root / 'summary.json', results)
    return int(any(result['status'] != 'passed' for result in results))


if __name__ == '__main__':
    sys.exit(main())
