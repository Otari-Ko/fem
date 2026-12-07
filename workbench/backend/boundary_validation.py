"""Validate Workbench boundary data against the FEM input and mesh."""

from graphlib import CycleError, TopologicalSorter
from functools import lru_cache
from itertools import combinations
import math
from pathlib import Path

import gmsh
import numpy as np

from locale_messages import tr
from mesh import cell_facets, gmsh_model


AXES = 'xyz'
UNIT = {'type': 'constant', 'value': 1.0}
BOUNDARY_BATCH = '_workbench_group'


def boundary_condition_law(item: dict) -> dict:
    return {key: value for key, value in item.items() if key not in ('group', BOUNDARY_BATCH)}


def boundary_records(entries: list) -> list[tuple[list[int], dict]]:
    """Return logical loads and their solver row indices in display order."""
    records = []
    tagged: dict[str, list] = {}
    for index, entry in enumerate(entries):
        if isinstance(entry, dict) and entry.get('kind') == 'periodic':
            records.append(([index], {'id': index + 1, 'groups': [], 'condition': boundary_condition_law(entry)}))
            continue
        if not isinstance(entry, dict) or not isinstance(entry.get('group'), str):
            continue
        marker = entry.get(BOUNDARY_BATCH)
        law = boundary_condition_law(entry)
        group = entry['group']
        candidates = tagged.setdefault(marker, []) if isinstance(marker, str) and marker else []
        record = next((record for record in candidates
                       if record[1]['condition'] == law and group not in record[1]['groups']), None)
        if record is None:
            record = ([index], {'id': index + 1, 'groups': [group], 'condition': law})
            candidates.append(record)
            records.append(record)
        else:
            record[0].append(index)
            record[1]['groups'].append(group)
    return records


def _number(value) -> bool:
    try:
        return type(value) in (int, float) and math.isfinite(value)
    except OverflowError:
        return False


def append_boundary_entries(existing: list, additions: list) -> list:
    """Keep existing entries and skip repeated displacement prescriptions."""
    def displacement_entry(item):
        if not isinstance(item, dict) or item.get('kind') != 'dirichlet':
            return None
        value = item.get('value', 0)
        if not (_number(value) or isinstance(value, list) and all(_number(v) for v in value)):
            return None
        entry = {'amplitude': '', 'value': 0, **item}
        entry.pop(BOUNDARY_BATCH, None)
        if 'coordinate_scale' in entry:
            scale = entry['coordinate_scale']
            if not isinstance(scale, dict) or not _number(scale.get('origin', 0)) or not _number(scale.get('length')):
                return None
            entry['coordinate_scale'] = {'origin': 0, **scale}
        return entry

    combined = list(existing)
    prescribed = [entry for item in existing if (entry := displacement_entry(item)) is not None]
    for item in additions:
        entry = displacement_entry(item)
        if entry is not None:
            if entry in prescribed:
                continue
            prescribed.append(entry)
        combined.append(item)
    return combined


def _check_amplitude(name: str, curve: dict) -> None:
    kind = curve.get('type') if isinstance(curve, dict) else None
    fields = {'constant': ('value',), 'ramp': ('t0', 't1', 'v0', 'v1'), 'sine': ('omega', 'phase', 'amp')}
    valid = False
    if isinstance(kind, str) and kind in fields:
        valid = all(_number(curve.get(field)) for field in fields[kind])
        if valid and kind == 'ramp':
            valid = curve['t0'] < curve['t1']
    elif kind == 'one_minus_cos':
        if not _number(curve.get('T')) or curve['T'] <= 0:
            raise ValueError(tr(f'Для амплитуды {name!r} задайте конечный период T > 0.',
                                f'Amplitude {name!r} requires a finite period T > 0.'))
        valid = True
    elif kind == 'table':
        points = curve.get('points')
        valid = isinstance(points, list) and bool(points) and all(
            isinstance(point, list) and len(point) == 2 and all(_number(value) for value in point) for point in points
        )
        if valid and any(a[0] >= b[0] for a, b in zip(points, points[1:])):
            raise ValueError(tr(f'Амплитуда {name!r}: времена в таблице должны строго возрастать.',
                                f'Amplitude {name!r}: table times must be strictly increasing.'))
    elif kind == 'user':
        params = curve.get('params')
        valid = isinstance(params, dict) and all(_number(value) for value in params.values()) and all(
            field in params for field in ('p_min', 'p_max', 'T', 't_ramp')
        )
        if valid:
            valid = params['T'] > 0 and params['t_ramp'] >= 0
    elif kind == 'sum':
        terms = curve.get('curves')
        valid = (isinstance(terms, list) and len(terms) >= 2
                 and all(isinstance(term, str) and term for term in terms)
                 and len(terms) == len(set(terms)))
    if not valid:
        raise ValueError(tr(f'Неверные параметры амплитуды {name!r} ({kind}).',
                            f'Invalid parameters for amplitude {name!r} ({kind}).'))

def _check_amplitudes(amplitudes: dict) -> None:
    dependencies = {}
    for name, curve in amplitudes.items():
        _check_amplitude(name, curve)
        if curve['type'] != 'sum':
            continue
        terms = curve['curves']
        for term in terms:
            if term not in amplitudes:
                raise ValueError(tr(f'В сумму {name!r} входит неизвестная кривая {term!r}.',
                                    f'Amplitude sum {name!r} references unknown curve {term!r}.'))
        dependencies[name] = terms
    try:
        TopologicalSorter(dependencies).prepare()
    except CycleError as error:
        chain = ' → '.join(error.args[1])
        raise ValueError(tr(f'Циклическая зависимость кривых: {chain}.',
                            f'Cyclic amplitude dependency: {chain}.')) from error


def _check_boundary(item: dict, groups: dict[str, int], amplitudes: dict, dimension: int) -> None:
    if not isinstance(item, dict):
        raise ValueError(tr('Каждое ГУ должно быть объектом JSON.', 'Each boundary condition must be a JSON object.'))
    kind, group = item.get('kind'), item.get('group')
    if kind == 'periodic':
        matrix = item.get('H')
        amplitude = item.get('amplitude')
        if ('group' in item or 'groups' in item or not isinstance(matrix, list) or len(matrix) != dimension
                or not all(isinstance(row, list) and len(row) == dimension and all(_number(v) for v in row)
                           for row in matrix)):
            raise ValueError(tr(f'Периодическое ГУ задаётся на всю ячейку матрицей H размера {dimension}×{dimension}.',
                                f'A periodic condition applies to the whole cell with a {dimension}×{dimension} matrix H.'))
        if not isinstance(amplitude, str) or not amplitude or amplitude not in amplitudes:
            raise ValueError(tr('Для периодического ГУ выберите именованную амплитуду.',
                                'Select a named amplitude for the periodic condition.'))
        if 'tolerance' in item and not (_number(item['tolerance']) and item['tolerance'] > 0):
            raise ValueError(tr('Допуск для периодичности должен быть положительным.', 'Periodic tolerance must be positive.'))
        return
    if kind not in ('dirichlet', 'pressure'):
        raise ValueError(tr(f'Неизвестный тип ГУ: {kind!r}. Доступны перемещения, давление и периодичность.',
                            f'Unknown boundary kind: {kind!r}. Choose displacement, pressure or periodicity.'))
    if not isinstance(group, str) or group not in groups:
        raise ValueError(tr(f'Группа ГУ {group!r} отсутствует в сетке.', f'Boundary group {group!r} is missing from the mesh.'))
    if kind == 'pressure' and groups[group] != dimension - 1:
        raise ValueError(tr(f'Давление на {group!r} требует группу граней.',
                            f'Pressure on {group!r} requires a facet group.'))
    amplitude = item.get('amplitude', '')
    if not isinstance(amplitude, str) or amplitude and amplitude not in amplitudes:
        raise ValueError(tr(f'У ГУ {group!r} неизвестная амплитуда {amplitude!r}.',
                            f'Boundary {group!r} references an unknown amplitude {amplitude!r}.'))
    value = item.get('value', 0 if kind == 'dirichlet' else None)
    if kind == 'pressure':
        if item.get('coordinate_scale') is not None:
            raise ValueError(tr(f'FEM не поддерживает пространственный профиль давления на {group!r}.',
                                f'FEM does not support a spatial pressure profile on {group!r}.'))
        if not _number(value):
            raise ValueError(tr(f'Давление на {group!r} должно быть конечным числом.',
                                f'Pressure on {group!r} must be a finite number.'))
        return
    fix = item.get('fix')
    if not isinstance(fix, list) or not fix or any(axis not in tuple(AXES[:dimension]) for axis in fix):
        raise ValueError(tr(f'Укажите допустимые компоненты перемещения для {group!r}.',
                            f'Select valid displacement components for {group!r}.'))
    if not (_number(value) or isinstance(value, list) and len(value) == 3 and all(_number(v) for v in value)):
        raise ValueError(tr(f'Перемещение на {group!r} должно быть числом или вектором из трёх чисел.',
                            f'Displacement on {group!r} must be a number or a vector of three numbers.'))
    if 'coordinate_scale' in item:
        scale = item['coordinate_scale']
        if not isinstance(scale, dict) or scale.get('axis') not in tuple(AXES[:dimension]) or not (
            _number(scale.get('origin', 0)) and _number(scale.get('length')) and scale['length'] > 0
        ):
            raise ValueError(tr(f'Некорректный coordinate_scale в ГУ {group!r}.',
                                f'Invalid coordinate_scale for {group!r}.'))


def _time_points(curve: dict, end: float, amplitudes: dict) -> list[float]:
    kind = curve['type']
    if kind == 'sum':
        return [t for term in curve['curves'] for t in _time_points(amplitudes[term], end, amplitudes)]
    if kind == 'ramp':
        return [curve['t0'], curve['t1']]
    if kind == 'table':
        return [point[0] for point in curve['points']]
    if kind == 'one_minus_cos':
        active = min(end, curve['T'])
        return [active * fraction for fraction in (0.25, 0.5, 0.75)]
    if kind == 'sine' and curve['omega']:
        active = min(end, math.tau / abs(curve['omega']))
        return [active * i / 13 for i in range(1, 13)]
    if kind == 'user':
        return [curve['params']['t_ramp'], *[end * i / 13 for i in range(1, 13)]]
    return []


def _amplitude(curve: dict, at: float, amplitudes: dict) -> float:
    kind = curve['type']
    if kind == 'sum':
        return sum(_amplitude(amplitudes[term], at, amplitudes) for term in curve['curves'])
    if kind == 'constant':
        return curve['value']
    if kind == 'ramp':
        return float(np.interp(at, (curve['t0'], curve['t1']), (curve['v0'], curve['v1'])))
    if kind == 'table':
        times, values = zip(*curve['points'])
        return float(np.interp(at, times, values))
    if kind == 'one_minus_cos':
        phase = math.remainder(at, curve['T']) / curve['T']
        return 2 * math.sin(math.pi * phase) ** 2
    if kind == 'sine':
        return curve['amp'] * math.sin(curve['omega'] * at + curve['phase'])
    params = curve['params']
    mean = 0.5 * (params['p_max'] + params['p_min'])
    amplitude = 0.5 * (params['p_max'] - params['p_min'])
    envelope = 0.5 * (1 - math.cos(math.pi * at / params['t_ramp'])) if at < params['t_ramp'] else 1
    return envelope * (mean + amplitude * math.sin(math.tau * at / params['T']))


def _prescribed(item: dict, axis: int, points: np.ndarray):
    value = item.get('value', 0.0)
    base = value[axis] if isinstance(value, list) else value
    scale = item.get('coordinate_scale')
    if scale is None:
        return base
    position = points[:, AXES.index(scale['axis'])]
    return base * (position - scale.get('origin', 0.0)) / scale['length']


def _groups_at_nodes(path: Path, names: set[str]) -> dict[str, dict[int, tuple]]:
    result = {name: {} for name in names}
    with gmsh_model(path):
        for dim, tag in gmsh.model.getPhysicalGroups():
            name = gmsh.model.getPhysicalName(dim, tag) or f'{dim}:{tag}'
            if name in result:
                nodes, values = gmsh.model.mesh.getNodesForPhysicalGroup(dim, tag)
                result[name].update(zip(nodes.tolist(), map(tuple, values.reshape(-1, 3).tolist())))
    return result


@lru_cache(maxsize=8)
def _exterior_pressure_groups(path: Path, mtime_ns: int, dimension: int) -> set[str]:
    """A pressure facet must belong to exactly one cell to have an outward side."""
    with gmsh_model(path):
        exterior = set()
        by_width = {}
        for _, facets in cell_facets(dimension):
            rows = np.sort(facets.reshape(-1, facets.shape[-1]), axis=1)
            by_width.setdefault(facets.shape[-1], []).append(rows)
        for blocks in by_width.values():
            faces, count = np.unique(np.concatenate(blocks), axis=0, return_counts=True)
            exterior.update(map(tuple, faces[count == 1]))
        groups = set()
        for _, tag in gmsh.model.getPhysicalGroups(dimension - 1):
            blocks = []
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dimension - 1, tag):
                types, _, nodes = gmsh.model.mesh.getElements(dimension - 1, entity)
                for kind, sequence in zip(types, nodes):
                    width = gmsh.model.mesh.getElementProperties(kind)[3]
                    blocks.append(np.sort(sequence.reshape(-1, width), axis=1))
            if blocks and all(tuple(face) in exterior for block in blocks for face in block):
                groups.add(gmsh.model.getPhysicalName(dimension - 1, tag) or f'{dimension - 1}:{tag}')
        return groups


def _check_overlaps(path: Path, conditions: list[dict], amplitudes: dict, end: float) -> None:
    dirichlet = [item for item in conditions if item['kind'] == 'dirichlet']
    pairs = [(first, second, set(first['fix']) & set(second['fix'])) for first, second in combinations(dirichlet, 2)]
    pairs = [(first, second, axes) for first, second, axes in pairs if axes]
    if not pairs:
        return
    nodes = _groups_at_nodes(path, {item['group'] for first, second, _ in pairs for item in (first, second)})
    for first, second, axes in pairs:
        group_a, group_b = first['group'], second['group']
        shared = sorted(nodes[group_a].keys() & nodes[group_b].keys())
        if not shared:
            continue
        points = np.asarray([nodes[group_a][node] for node in shared])
        law_a = amplitudes.get(first.get('amplitude'), UNIT)
        law_b = amplitudes.get(second.get('amplitude'), UNIT)
        times = sorted({t for t in (0., end, *_time_points(law_a, end, amplitudes),
                                    *_time_points(law_b, end, amplitudes))
                        if 0 <= t <= end})
        for axis in sorted(axes):
            left = _prescribed(first, AXES.index(axis), points)
            right = _prescribed(second, AXES.index(axis), points)
            for at in times:
                same = np.isclose(left * _amplitude(law_a, at, amplitudes),
                                  right * _amplitude(law_b, at, amplitudes), rtol=1e-10, atol=1e-12)
                if not np.all(same):
                    count = len(shared) if np.ndim(same) == 0 else int(np.count_nonzero(~same))
                    raise ValueError(tr(f'Несовместимые ГУ {group_a!r} и {group_b!r}: '
                                        f'разные U{axis.upper()} на {count} общих узлах при t={at:g}.',
                                        f'Conflicting boundary conditions {group_a!r} and {group_b!r}: '
                                        f'different U{axis.upper()} at {count} shared nodes at t={at:g}.'))


def check_boundary_conditions(path: Path, data: dict, groups: list[dict], time: dict, dimension: int) -> None:
    if not isinstance(data, dict) or not isinstance(data.get('boundary', []), list):
        raise ValueError(tr('Проверьте раздел boundary_conditions.boundary.',
                            'Check boundary_conditions.boundary.'))
    amplitudes = data.get('amplitudes', {})
    if not isinstance(amplitudes, dict):
        raise ValueError(tr('Амплитуды должны быть объектом по именам.', 'Amplitudes must be an object keyed by name.'))
    _check_amplitudes(amplitudes)
    allowed = {group['name']: group['dimension'] for group in groups if group['dimension'] == dimension - 1}
    conditions = data.get('boundary', [])
    for item in conditions:
        _check_boundary(item, allowed, amplitudes, dimension)
        if item['kind'] == 'pressure' and item['group'] not in _exterior_pressure_groups(path, path.stat().st_mtime_ns, dimension):
            group = item['group']
            raise ValueError(tr(f'У группы {group!r} есть грани без единственной внешней стороны. Для давления выберите наружную поверхность.',
                                f'Group {group!r} has facets without a unique outward side. Select an exterior surface for pressure.'))
    if sum(item['kind'] == 'periodic' for item in conditions) > 1:
        raise ValueError(tr('Для ячейки допустимо одно периодическое ГУ.', 'Only one periodic condition is allowed per cell.'))
    end = time.get('t_end') if isinstance(time, dict) else None
    if _number(end) and end > 0:
        _check_overlaps(path, conditions, amplitudes, end)
