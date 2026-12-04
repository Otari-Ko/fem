"""Read and summarize artifacts produced by a Workbench FEM run."""

import csv
from functools import lru_cache
import math
import os
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET

import numpy as np

from locale_messages import tr
from project import VOXEL_PATCH_FACES, read_json, run_directory, run_status
from run_frames import saved_frames


SOLVER_STEPS = re.compile(r'^\[fem_run\] solver:[^\n]*\bsteps=(\d+)\b', re.MULTILINE)
SOLVER_PROGRESS = re.compile(r'^\[fem_run\] progress: step=(\d+)/(\d+) t=(\d\.\d+e[+-]\d+)\n', re.MULTILINE)
VTU_STEP = re.compile(r'_(\d{6,})$')
PLOT_BUCKETS = 1200
FIELD_STATISTICS = ('minimum', 'mean', 'maximum')


def _artifact(run_dir: Path, path: str) -> Path:
    file = (run_dir / path).resolve()
    if not file.is_relative_to(run_dir) or not file.is_file():
        raise ValueError(tr('Файл прогона недоступен.', 'The run artifact is unavailable.'))
    return file


def run_console(project: Path, run_id: str) -> dict:
    directory = run_directory(project, run_id)
    with _artifact(directory, 'run.log').open('rb') as stream:
        stream.seek(max(0, os.fstat(stream.fileno()).st_size - 100000))
        text = stream.read(100000).decode('utf-8', errors='replace')
        log_modified = os.fstat(stream.fileno()).st_mtime
    result = {'text': text}
    for progress in SOLVER_PROGRESS.finditer(text):
        step, total, simulation_time = int(progress[1]), int(progress[2]), float(progress[3])
        if 0 <= step <= total and total > 0 and math.isfinite(simulation_time):
            result.update(completed_step=step, total_steps=total, simulation_time=simulation_time)

    running = not (directory / 'status.json').is_file()
    if running:
        marker = directory / '.running'
        if marker.is_file():
            now = time.time()
            result['elapsed_seconds'] = max(0, int(now - marker.stat().st_mtime))
            result['log_idle_seconds'] = max(0, int(now - log_modified))
    if not running and 'completed_step' not in result:
        return result

    try:
        case = read_json(_artifact(directory, 'case.json'))
        if 'completed_step' in result:
            dt, end_time = case['time']['dt'], case['time']['t_end']
            if math.isfinite(dt) and dt > 0:
                result['time_step'] = dt
            if math.isfinite(end_time) and end_time > 0:
                result['end_time'] = end_time
        else:
            stem = case['output']['stem']
            if isinstance(stem, str):
                latest = next(saved_frames(directory, stem, newest_first=True), None)
                if latest is not None:
                    result['saved_step'] = latest[0]
            planned = SOLVER_STEPS.search(text)
            if planned:
                result['total_steps'] = int(planned[1])
            else:
                dt, end = case['time']['dt'], case['time']['t_end']
                if 0 < dt < math.inf and 0 < end < math.inf:
                    count = max(1, math.ceil(math.nextafter(end / dt, 0.0)))
                    if count < 2_147_483_647:
                        result['total_steps'] = count
    except (OSError, ValueError, TypeError, KeyError, ArithmeticError):
        # Older or incomplete run directories still have a readable log.
        pass
    return result


def inspect_run(project: Path, run_id: str, section: str = 'summary') -> dict:
    status = run_status(project, run_id)
    if section not in ('summary', 'mesh', 'materials', 'boundary_conditions', 'time', 'output', 'probes', 'stability'):
        raise ValueError(tr('Неизвестный раздел постановки.', 'Unknown case section.'))
    directory = project / 'runs' / run_id
    case = read_json(_artifact(directory, 'case.json'))
    if section != 'summary':
        return {'run_id': run_id, 'section': section, 'value': case.get(section)}
    meta = read_json(_artifact(directory, 'meta.json')) if (directory / 'meta.json').exists() else None
    counts = {}
    with _artifact(directory, status['log_path']).open(encoding='utf-8', errors='replace') as stream:
        match = SOLVER_STEPS.search(stream.read(16384))
    if match:
        steps = int(match[1])
        if status['state'] == 'succeeded':
            counts.update(
                integration_steps=steps,
                states_including_initial=steps + 1,
                step_count_summary=tr(
                    f'Число шагов интегрирования равно {steps}. Число состояний с начальным равно {steps + 1}.',
                    f'{steps} integration steps completed. {steps + 1} states including the initial state.',
                ),
            )
        else:
            counts['planned_integration_steps'] = steps
    return {**status, 'meta': meta, 'mesh': case.get('mesh'), 'time': case.get('time'), 'output': case.get('output'),
            'material_types': sorted({m['type'] for m in case.get('materials', {}).values()}),
            'probes': case.get('probes', {}).get('fields', []), **counts}


def log_tail(project: Path, run_id: str, lines: int) -> dict:
    status = run_status(project, run_id)
    if type(lines) is not int or not 1 <= lines <= 100:
        raise ValueError(tr('Укажите от 1 до 100 строк журнала.', 'Request between 1 and 100 log lines.'))
    path = _artifact(project / 'runs' / run_id, status['log_path'])
    with path.open('rb') as stream:
        offset = max(0, path.stat().st_size - 12000)
        stream.seek(offset)
        tail = stream.read().decode(encoding='utf-8', errors='replace').splitlines()
    if offset:
        tail = tail[1:]
    return {**status, 'tail': '\n'.join(tail[-lines:]), 'truncated': offset > 0 or len(tail) > lines}


def _completed_artifact(project: Path, run_id: str, key: str) -> tuple[Path, Path]:
    status = run_status(project, run_id)
    if status['state'] != 'succeeded':
        raise ValueError(tr('Для анализа нужен завершённый успешный прогон.', 'Analysis requires a successful run.'))
    if key not in status:
        raise ValueError(tr('Выходной файл не задан в этом прогоне.', 'This run did not produce the requested output.'))
    directory = project / 'runs' / run_id
    return directory, _artifact(directory, status[key])


def _probe_reader(stream) -> tuple[csv.DictReader, list[str]]:
    reader = csv.DictReader(stream)
    columns = reader.fieldnames or []
    if not {'step', 't'} <= set(columns) or len(set(columns)) != len(columns):
        raise ValueError(tr('Некорректный заголовок CSV проб.', 'Invalid probe CSV header.'))
    return reader, columns


def analyze_probes(project: Path, run_id: str, column: str = '', x_column: str = 't') -> dict:
    _, path = _completed_artifact(project, run_id, 'csv_path')
    with path.open(encoding='utf-8', newline='') as stream:
        reader, columns = _probe_reader(stream)
        if column and (column not in columns or x_column not in columns):
            raise ValueError(tr('Запрошенный столбец отсутствует в CSV.', 'A requested column is missing from the CSV.'))
        first = last = None
        first_sample = last_sample = minimum = maximum = peak = None
        rows = finite = invalid = 0
        area = 0.0
        for row in reader:
            rows += 1
            try:
                step, time = int(row['step']), float(row['t'])
                if step < 0 or not math.isfinite(time):
                    raise ValueError
            except (TypeError, ValueError):
                raise ValueError(tr(f'Некорректные step или t в строке {rows + 1} CSV.',
                                    f'Invalid step or t in CSV row {rows + 1}.')) from None
            point = {'step': step, 't': time}
            first = first or point
            last = point
            if not column:
                continue
            try:
                x, y = float(row[x_column]), float(row[column])
                if not math.isfinite(x) or not math.isfinite(y):
                    raise ValueError
            except (TypeError, ValueError):
                invalid += 1
                continue
            sample = {**point, 'x': x, 'value': y}
            finite += 1
            if first_sample is None:
                first_sample = minimum = maximum = peak = sample
            else:
                area += (0.5 * y + 0.5 * last_sample['value']) * (x - last_sample['x'])
                if y < minimum['value']:
                    minimum = sample
                if y > maximum['value']:
                    maximum = sample
                if abs(y) > abs(peak['value']):
                    peak = sample
            last_sample = sample
    result = {'run_id': run_id, 'csv_path': str(path), 'columns': columns, 'rows': rows,
              'first_row': first, 'last_row': last}
    if not column:
        return result
    result.update(column=column, x_column=x_column, finite_rows=finite, invalid_rows=invalid)
    if finite:
        result.update(first=first_sample, last=last_sample, minimum=minimum, maximum=maximum, peak_absolute=peak)
    if finite > 1 and not invalid:
        result['integral_y_dx'] = area if math.isfinite(area) else None
    return result


def _read_array(node: ET.Element, rows: int) -> np.ndarray:
    components = int(node.get('NumberOfComponents', '1'))
    if node.get('format', 'ascii') != 'ascii' or components < 1:
        raise ValueError(tr('Поддерживаются текстовые массивы VTU решателя FEM.', 'Only FEM ASCII VTU arrays are supported.'))
    values = np.fromstring(node.text or '', dtype=float, sep=' ')
    if values.size != rows * components:
        raise ValueError(tr('Размер поля VTU не совпадает с сеткой.', 'VTU field size does not match the mesh.'))
    return values.reshape(rows, components)


def _plot_frame(directory: Path, selected: ET.Element) -> tuple[float, Path]:
    time = float(selected.attrib['timestep'])
    if not math.isfinite(time):
        raise ValueError(tr('Некорректное время кадра PVD.', 'Invalid PVD frame time.'))
    return time, _artifact(directory, selected.attrib['file'])


def _vtu_arrays(vtu: Path) -> dict:
    pieces = ET.parse(vtu).findall('./UnstructuredGrid/Piece')
    if len(pieces) != 1:
        raise ValueError(tr('Ожидается один блок UnstructuredGrid FEM.', 'Expected one FEM UnstructuredGrid piece.'))
    piece = pieces[0]
    arrays = {}
    for location, count in (('PointData', 'NumberOfPoints'), ('CellData', 'NumberOfCells')):
        for node in piece.findall(f'./{location}/DataArray'):
            arrays[node.attrib['Name']] = (node, location, int(piece.attrib[count]))
    return arrays


def _field_values(data: np.ndarray, field: str, component: int | None) -> np.ndarray:
    components = data.shape[1]
    if component is not None:
        if type(component) is not int or not 0 <= component < components:
            raise ValueError(tr('Индекс компоненты вне диапазона.', 'Component index is out of range.'))
        return data[:, component]
    if components == 1:
        return data[:, 0]
    if field in ('Displacement', 'Velocity'):
        with np.errstate(over='ignore', invalid='ignore'):
            return np.hypot.reduce(data, axis=1)
    raise ValueError(tr('Для тензорного поля укажите компоненту или выберите CauchyMises.',
                        'For a tensor field, specify a component or select CauchyMises.'))


def _min_mean_max(values: np.ndarray) -> tuple[float, float, float]:
    minimum, maximum = float(values.min()), float(values.max())
    amplitude = max(abs(minimum), abs(maximum))
    mean = float(np.mean(values / amplitude)) * amplitude if amplitude else 0.0
    return minimum, mean, maximum


def analyze_field(project: Path, run_id: str, field: str = '', frame: int = -1,
                  component: int | None = None, region_id: int | None = None) -> dict:
    directory, pvd = _completed_artifact(project, run_id, 'pvd_path')
    frames = ET.parse(pvd).findall('./Collection/DataSet')
    if type(frame) is not int or not -1 <= frame < len(frames) or not frames:
        raise ValueError(tr('Кадр отсутствует. Нумерация с 0, -1 — последний кадр.',
                            'Frame is unavailable. Numbering starts at 0, and -1 selects the last frame.'))
    time, vtu = _plot_frame(directory, frames[frame])
    arrays = _vtu_arrays(vtu)
    result = {'run_id': run_id, 'pvd_path': str(pvd), 'vtu_path': str(vtu), 'frames': len(frames),
              'frame': frame % len(frames), 't': time}
    if step := VTU_STEP.search(vtu.stem):
        result['step'] = int(step[1])
    if not field:
        result['fields'] = [{'name': name, 'location': location, 'components': int(node.get('NumberOfComponents', '1'))}
                            for name, (node, location, _) in arrays.items()]
        return result
    if field not in arrays:
        raise ValueError(tr('Поле не записано в этом кадре. Запросите список полей.',
                            'This field is absent from the frame. Request the field list.'))
    node, location, rows = arrays[field]
    data = _read_array(node, rows)
    result.update(field=field, location=location)
    if region_id is not None:
        if location != 'CellData' or 'region_id' not in arrays or type(region_id) is not int or region_id < 0:
            raise ValueError(tr('Для среза по зерну нужно поле CellData и записанный region_id.',
                                'Region filtering requires CellData and saved region_id.'))
        region_values = _read_array(arrays['region_id'][0], rows)[:, 0]
        data = data[region_values == region_id]
        if not len(data):
            raise ValueError(tr('Такого region_id в кадре нет.', 'This region_id is absent from the frame.'))
        result['region_id'] = region_id
    values = _field_values(data, field, component)
    if component is not None:
        result['component'] = component
    elif data.shape[1] > 1:
        result['measure'] = 'magnitude'
    finite = values[np.isfinite(values)]
    result.update(count=len(values), finite_count=len(finite), nonfinite_count=len(values) - len(finite))
    if len(finite) and field == 'region_id':
        ids, counts = np.unique(finite, return_counts=True)
        result['regions'] = {str(int(value)): int(count) for value, count in zip(ids, counts)}
    elif len(finite):
        minimum, mean, maximum = _min_mean_max(finite)
        result.update(minimum=minimum, maximum=maximum, mean=mean)
    return result


def analyze_voxel_shear_patch(project: Path, run_id: str) -> dict:
    """Measure final cell-average Cauchy stresses on the affine voxel patch."""
    directory, pvd = _completed_artifact(project, run_id, 'pvd_path')
    case = read_json(_artifact(directory, 'case.json'))
    conditions = case.get('boundary_conditions', {}).get('boundary', [])
    shear_groups = {bc.get('group') for bc in conditions
                    if bc.get('fix') == ['x'] and (bc.get('coordinate_scale') or {}).get('axis') == 'y'}
    if 'shear_boundary' not in shear_groups and not set(VOXEL_PATCH_FACES) <= shear_groups:
        raise ValueError(tr('Выберите прогон воксельного патч-теста с заданным сдвигом на всей границе.',
                            'Choose a voxel patch run with affine shear on the whole exterior.'))
    frames = ET.parse(pvd).findall('./Collection/DataSet')
    if not frames:
        raise ValueError(tr('В PVD нет кадров.', 'The PVD has no frames.'))
    end_time, vtu = _plot_frame(directory, frames[-1])
    arrays = _vtu_arrays(vtu)
    if not {'CauchyStress', 'region_id'} <= arrays.keys():
        raise ValueError(tr('В кадре нужны поля CauchyStress и region_id.', 'The frame needs CauchyStress and region_id.'))
    node, location, count = arrays['CauchyStress']
    stresses = _read_array(node, count)
    region_node, region_location, region_count = arrays['region_id']
    regions = _read_array(region_node, region_count)
    if (location != 'CellData' or region_location != 'CellData' or not count
            or stresses.shape != (count, 6) or regions.shape != (count, 1)
            or not np.isfinite(stresses).all() or not np.isfinite(regions).all()
            or not ((regions >= 0) & (regions == np.floor(regions))).all()):
        raise ValueError(tr('Ожидаются конечные напряжения и индексы подобластей ячеек.',
                            'Expected finite cell stresses and region indices.'))
    regions = regions[:, 0]
    components = {}
    for label, values in zip(('XX', 'YY', 'ZZ', 'XY', 'YZ', 'XZ'), stresses.T):
        minimum, mean, maximum = _min_mean_max(values)
        components[label] = {'minimum': minimum, 'mean': mean, 'maximum': maximum, 'spread': maximum - minimum}

    materials = list(case['materials'].values())
    identity = {'type': 'euler_bunge', 'angles': [0, 0, 0]}
    first = materials[0]
    uniform_material = all(
        'file' not in material.get('orientation', {}) and material.get('type') == first.get('type')
        and material.get('params') == first.get('params')
        and material.get('orientation', identity) == first.get('orientation', identity)
        for material in materials)
    scale = max(abs(row['mean']) for row in components.values())
    tolerance = 0.001
    ratio = max(row['spread'] for row in components.values()) / scale if scale else None
    expected_end = case['time']['t_end']
    at_end = end_time >= expected_end or math.isclose(end_time, expected_end, rel_tol=1e-10)
    criterion_applies = uniform_material and at_end and end_time >= 1.0 and ratio is not None
    by_region = []
    for region_id in np.unique(regions):
        values = stresses[regions == region_id, 3]
        minimum, mean, maximum = _min_mean_max(values)
        by_region.append({'region_id': int(region_id), 'count': len(values),
                          'minimum': minimum, 'mean': mean, 'maximum': maximum})
    return {'run_id': run_id, 'pvd_path': str(pvd), 'vtu_path': str(vtu), 't': end_time, 'elements': count,
            'components': components, 'xy_by_region': by_region, 'criterion_applies': criterion_applies,
            'relative_spread': ratio, 'relative_tolerance': tolerance,
            'passed': ratio <= tolerance if criterion_applies else None}


def run_plot_options(project: Path, run_id: str, source: str) -> dict:
    if source == 'fields':
        return {'fields': analyze_field(project, run_id)['fields']}
    if source != 'probes':
        raise ValueError(tr('Неизвестный источник графика.', 'Unknown chart data source.'))
    directory, path = _completed_artifact(project, run_id, 'csv_path')
    with path.open(encoding='utf-8-sig', newline='') as stream:
        _, columns = _probe_reader(stream)
    probes = []
    if (directory / 'case.json').is_file():
        probes = read_json(_artifact(directory, 'case.json')).get('probes', {}).get('fields', [])
    reaction = next((probe['name'] for probe in probes
                     if probe.get('type') == 'reaction' and probe.get('name') in columns), None)
    return {'columns': columns, 'default_column': reaction}


def _plot_curve(points: list) -> dict:
    finite = [point for point in points if point is not None]
    if not finite:
        return {'points': [], 'samples': 0, 'missing': len(points)}
    peak = max(finite, key=lambda point: abs(point[1]))
    missing = len(points) - len(finite)
    if len(points) <= PLOT_BUCKETS * 6:
        return {'points': points, 'samples': len(finite), 'missing': missing, 'peak': peak}

    # Keep ends, extrema on both axes, and breaks in file order.
    stride = math.ceil(len(points) / PLOT_BUCKETS)
    reduced = []
    for start in range(0, len(points), stride):
        bucket = points[start:start + stride]
        valid = [index for index, point in enumerate(bucket) if point is not None]
        selected = {0, len(bucket) - 1}
        if valid:
            for axis in (0, 1):
                selected.add(min(valid, key=lambda i: bucket[i][axis]))
                selected.add(max(valid, key=lambda i: bucket[i][axis]))
        previous = -1
        for index in sorted(selected):
            if reduced and reduced[-1] is not None and None in bucket[previous + 1:index]:
                reduced.append(None)
            reduced.append(bucket[index])
            previous = index
    return {'points': reduced, 'samples': len(finite), 'missing': missing, 'peak': peak}


@lru_cache(maxsize=16)
def _field_history(pvd: Path, stamp: int, field: str, component: int | None) -> list:
    frames = ET.parse(pvd).findall('./Collection/DataSet')
    history = []
    for frame in frames:
        time, vtu = _plot_frame(pvd.parent, frame)
        arrays = _vtu_arrays(vtu)
        if field not in arrays:
            history.append((time, None))
            continue
        node, _, rows = arrays[field]
        values = _field_values(_read_array(node, rows), field, component)
        finite = values[np.isfinite(values)]
        history.append((time, _min_mean_max(finite) if len(finite) else None))
    return history


def run_plot_series(project: Path, run_id: str, source: str, value: str, x_column: str = 't',
                    component: int | None = None, statistic: str = 'mean') -> dict:
    if source == 'fields':
        if statistic not in FIELD_STATISTICS or not value or value == 'region_id':
            raise ValueError(tr('Выберите поле и способ усреднения.', 'Select a field and a reduction.'))
        _, pvd = _completed_artifact(project, run_id, 'pvd_path')
        index = FIELD_STATISTICS.index(statistic)
        points = [(time, stats[index]) if stats is not None else None
                  for time, stats in _field_history(pvd, pvd.stat().st_mtime_ns, value, component)]
        return _plot_curve(points)
    if source != 'probes':
        raise ValueError(tr('Неизвестный источник графика.', 'Unknown chart data source.'))
    _, path = _completed_artifact(project, run_id, 'csv_path')
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader, columns = _probe_reader(stream)
        if value not in columns or x_column not in columns:
            raise ValueError(tr('Выбранного столбца нет в этом CSV.', 'The selected column is absent from this CSV.'))
        points = []
        for row in reader:
            try:
                x, y = float(row[x_column]), float(row[value])
                point = (x, y) if math.isfinite(x) and math.isfinite(y) else None
            except (TypeError, ValueError):
                point = None
            points.append(point)
    return _plot_curve(points)
