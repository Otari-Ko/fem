"""Project storage and the adapter to the FEM command and its existing MCP."""

import asyncio
from collections import defaultdict, deque
from contextlib import ExitStack
from copy import deepcopy
import csv
import fcntl
from functools import lru_cache
from filecmp import cmp
from itertools import cycle, groupby
import json
import math
import os
from pathlib import Path
import re
import random
import shutil
import subprocess
import tempfile
from threading import RLock
import uuid

from mcp.client import Client
from mcp.client.stdio import StdioServerParameters

from boundary_validation import (BOUNDARY_BATCH, append_boundary_entries, boundary_condition_law,
                                 boundary_records, check_boundary_conditions)
from cad_mesh import cad_surface_memberships, generate_cad, mesh_imported_cad
from cad_recipe import AddGrains, CadGrainSplit, CadMeshOptions, CadModel, CadRecipe, ConfiguredMeshGrains, CrystalParameters, InclusionMaterial, InclusionShape, MeshGrains, RemoveDuplicateSurface, SineCut, SurfacePartition
from locale_messages import tr
from mesh import SIMPLEX_NAMES, describe_mesh, duplicate_surface_groups, element_edge_lengths, generate_cube, import_mesh, partition_voxel_layers, remove_duplicate_surface_group, section_mesh, split_voxel_layers, subdivide_hex8, write_surface_names
from periodic_rve import audit as audit_rve, write_aligned
from mesh_mass import mass_report
from mesh_edits import apply_grain_layout, edit_hex_mesh
from surface_partition import partition_surface
from mesh_generation import generate_part
from paraview_scene import has_finite_geometry
from paraview_session import command_view, export_status, latest_view_run, open_preview, open_view
from run_frames import saved_frames
from zai_models import DEFAULT_MODEL, DEFAULT_REASONING_EFFORT, REASONING_OUTPUT_TOKENS


CONFIG_HOME = Path(os.environ.get('XDG_CONFIG_HOME', Path.home() / '.config'))
CONFIG = Path(os.environ.get('FEM_GUI_CONFIG_DIR', CONFIG_HOME / 'fem-gui')).expanduser()
SETTINGS_FILE = CONFIG / 'settings.json'
ZAI_KEY_FILE = CONFIG / 'credentials' / 'zai-key.json'
RUN_ID = re.compile(r'[a-f0-9]{32}')
START_REQUEST_FIELD = '_workbench_start_request'
RUN_CONFIGURATION_FIELD = '_workbench_grain_configuration'
RUN_BATCH_FIELD = '_workbench_configuration_batch'
MAX_CONFIGURATION_BATCH = 32
GRAIN_LAYOUT_ACTIONS = {'add_mesh_grains', 'repartition_mesh_grains', 'orient_voxel_layers', 'create_crystal_inclusion'}
SURFACE_ACTIONS = {'split_surface', 'rename_surface_groups', 'remove_duplicate_surface_group'}
RUN_ESTIMATE = re.compile(r'^\[fem_run\] estimate: sampled_steps=(\d+) total_steps=(\d+) '
                          r'sample_seconds=(\d\.\d+e[+-]\d+) estimated_seconds=(\d\.\d+e[+-]\d+)$', re.MULTILINE)
PROJECT_LOCK = RLock()
BUNGE_HEADER = 'group,phi1,Phi,phi2'
ORIENTATION_KEYS = {'angles', 'axis', 'origin', 'file'}


def read_json(path: Path):
    return json.loads(path.read_text(encoding='utf-8'))


def write_json(path: Path, value):
    rendered = json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n'
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent, delete=False) as pending:
        temporary = Path(pending.name)
        pending.write(rendered)
    temporary.replace(path)


def load_settings() -> dict:
    parent = Path(__file__).resolve().parents[2]
    detected = next((root for root in (parent, parent / 'fem') if (root / 'tools/fem_mcp.py').is_file()), '')
    data_dir = Path(os.environ.get('XDG_DATA_HOME', Path.home() / '.local/share'))
    local_dsh = data_dir / 'fem-gui/dsh/node_modules/.bin/dsh'
    detected_dsh = str(local_dsh) if local_dsh.is_file() else shutil.which('dsh') or ''
    defaults = {
        'fem_root': str(os.environ.get('FEM_ROOT', str(detected))),
        'solver': '',
        'gmsh': shutil.which('gmsh') or '',
        'paraview': shutil.which('paraview') or '',
        'dsh': os.environ.get('DSH_BIN', detected_dsh),
        'last_project': '',
        'recent_projects': [],
        'model': DEFAULT_MODEL,
        'reasoning_effort': DEFAULT_REASONING_EFFORT,
        'language': 'ru',
    }
    if SETTINGS_FILE.is_file():
        defaults.update({k: v for k, v in read_json(SETTINGS_FILE).items() if k in defaults})
    recent = defaults['recent_projects']
    if not isinstance(recent, list):
        recent = []
    defaults['recent_projects'] = list(dict.fromkeys(
        entry for entry in [defaults['last_project'], *recent] if isinstance(entry, str) and entry))
    defaults['model'] = defaults['model'] or DEFAULT_MODEL
    effort = defaults['reasoning_effort']
    if not isinstance(effort, str) or effort not in REASONING_OUTPUT_TOKENS:
        defaults['reasoning_effort'] = DEFAULT_REASONING_EFFORT
    defaults['language'] = 'en' if defaults['language'] == 'en' else 'ru'
    return defaults


def save_settings(changes: dict) -> dict:
    with PROJECT_LOCK:
        merged = load_settings()
        for field in ('fem_root', 'solver', 'gmsh', 'paraview', 'dsh', 'last_project', 'model'):
            if field in changes:
                merged[field] = str(changes[field]).strip()
        if 'last_project' in changes and (path := merged['last_project']):
            merged['recent_projects'] = [path, *(item for item in merged['recent_projects'] if item != path)]
        if 'reasoning_effort' in changes:
            effort = changes['reasoning_effort']
            if not isinstance(effort, str) or effort not in REASONING_OUTPUT_TOKENS:
                raise ValueError(tr('Выберите уровень рассуждений low, high или max.',
                                    'Choose low, high, or max reasoning effort.'))
            merged['reasoning_effort'] = effort
        if 'language' in changes:
            if changes['language'] not in ('ru', 'en'):
                raise ValueError(tr('Выберите русский или английский язык.', 'Choose Russian or English.'))
            merged['language'] = changes['language']
        CONFIG.mkdir(parents=True, exist_ok=True)
        write_json(SETTINGS_FILE, merged)
        return merged


def saved_zai_key() -> str:
    try:
        value = read_json(ZAI_KEY_FILE)
    except FileNotFoundError:
        return ''
    return value.strip() if isinstance(value, str) else ''


def save_zai_key(value: str | None) -> None:
    if value is not None and not isinstance(value, str):
        raise ValueError(tr('Ключ Z.AI должен быть строкой.', 'The Z.AI key must be a string.'))
    key = value.strip() if value is not None else ''
    if any(character.isspace() or not character.isprintable() for character in key):
        raise ValueError(tr('Внутри ключа Z.AI есть пробел или перевод строки. Скопируйте ключ целиком.',
                            'The Z.AI key contains whitespace. Copy the full key and try again.'))
    with PROJECT_LOCK:
        if value is None:
            ZAI_KEY_FILE.unlink(missing_ok=True)
        elif key:
            ZAI_KEY_FILE.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            write_json(ZAI_KEY_FILE, key)


def command_path(command: str, label: str) -> str:
    found = shutil.which(os.path.expanduser(command)) if command else None
    if not found:
        raise ValueError(tr(f'Укажите путь к {label} в настройках.', f'Select the path to {label} in Settings.'))
    return found


def fem_solver_path(settings: dict) -> Path:
    return Path(settings['solver'] or Path(settings['fem_root']) / 'build/fem_run').expanduser().resolve()


async def solver_tool(project: Path, name: str, args: dict) -> dict:
    settings = load_settings()
    root = Path(settings['fem_root']).expanduser().resolve()
    config = project_state(project)
    if config['solver'] != 'fem':
        raise ValueError(tr('Этот адаптер решателя недоступен.', 'This solver adapter is unavailable.'))
    script = root / 'tools/fem_mcp.py'
    if not script.is_file():
        raise ValueError(tr('Укажите каталог FEM с файлом tools/fem_mcp.py в настройках.', 'Select the FEM directory containing tools/fem_mcp.py in Settings.'))
    solver = fem_solver_path(settings)
    if name in ('fem_start', 'fem_start_batch') and not os.access(solver, os.X_OK):
        raise ValueError(tr('Соберите FEM или укажите исполняемый файл fem_run в настройках.', 'Build FEM or select the fem_run executable in Settings.'))
    command = command_path(os.environ.get('UV_BIN', 'uv'), 'uv')
    arguments = ['run', '--quiet', '--script', str(script)]
    if name in ('fem_start', 'fem_start_batch') and (stdbuf := shutil.which('stdbuf')):
        # FEM inherits line-buffered stdout through the detached MCP worker.
        command, arguments = stdbuf, ['-oL', '-eL', command, *arguments]
    environment = {'FEM_MCP_SOLVER': str(solver), 'FEM_MCP_RUNS': str(project / 'runs')}
    if cache := os.environ.get('UV_CACHE_DIR'):
        environment['UV_CACHE_DIR'] = cache
    params = StdioServerParameters(command=command, args=arguments, cwd=str(root), env=environment)
    async with Client(params, read_timeout_seconds=20) as client:
        result = await client.call_tool(name, args)
    if result.is_error:
        raise ValueError(' '.join(block.text for block in result.content if hasattr(block, 'text')))
    return result.structured_content


def open_project(directory: str) -> Path:
    if not directory:
        raise ValueError(tr('Выберите каталог проекта.', 'Choose a project directory.'))
    project = Path(directory).expanduser().resolve()
    if not project.is_dir() or not (project / 'project.json').is_file():
        raise ValueError(tr('В выбранном каталоге нет проекта FEM Workbench.', 'The selected directory contains no FEM Workbench project.'))
    project_state(project)
    return project


def recent_projects() -> list[dict]:
    result = {}
    for path in load_settings()['recent_projects']:
        try:
            project = Path(path).expanduser().resolve()
            name = project_state(project).get('name')
            if isinstance(name, str) and name:
                result[str(project)] = {'path': str(project), 'name': name}
        except (OSError, ValueError, RuntimeError, TypeError, AttributeError):
            continue
    return list(result.values())


def experiments_directory() -> Path:
    if directory := os.environ.get('FEM_GUI_EXPERIMENTS_DIR'):
        return Path(directory).expanduser()
    for root in Path(__file__).resolve().parents[1:]:
        if (root / 'src-tauri' / 'tauri.conf.json').is_file():
            return root / 'experiments'
    data = Path(os.environ.get('XDG_DATA_HOME') or Path.home() / '.local/share').expanduser()
    return data / 'fem-gui' / 'experiments'


def create_project(directory: str | Path | None, name: str) -> Path:
    name = name.strip()
    if not name or name in ('.', '..') or any(char in name for char in '/\\\x00'):
        raise ValueError(tr('Введите имя проекта без разделителей пути.', 'Enter a project name without path separators.'))
    if directory is None:
        directory = experiments_directory()
        directory.mkdir(parents=True, exist_ok=True)
    elif not directory or not Path(directory).is_dir():
        raise ValueError(tr('Выберите родительский каталог проекта.', 'Choose a parent directory for the project.'))
    project = Path(directory).resolve() / name
    try:
        project.mkdir()
    except FileExistsError as error:
        raise ValueError(tr('Папка с таким именем уже существует.', 'A folder with this name already exists.')) from error
    try:
        for child in ('inputs', 'runs', 'skills'):
            (project / child).mkdir()
        write_json(project / 'project.json', {'version': 1, 'name': name, 'solver': 'fem',
                                             'revision': 0, 'case': None, 'mesh': None, 'extensions': []})
    except OSError:
        shutil.rmtree(project, ignore_errors=True)
        raise
    return project


def project_state(project: Path) -> dict:
    data = read_json(project / 'project.json')
    if data.get('version') != 1:
        raise ValueError(tr('Версия формата этого проекта не поддерживается.', 'This project format version is unsupported.'))
    return _restore_boundary_grouping(project, data)


def _boundary_entries(state: dict) -> list:
    section = (state.get('case') or {}).get('boundary_conditions')
    rows = section.get('boundary') if isinstance(section, dict) else None
    return rows if isinstance(rows, list) and all(isinstance(item, dict) for item in rows) else []


@lru_cache(maxsize=24)
def _legacy_boundary_markers(project: Path, revision: int, history_json: str, rows_json: str) -> tuple:
    """Recover unchanged legacy batches from contiguous, equal-law appends in revision history."""
    chain = [(revision, json.loads(history_json), json.loads(rows_json))]
    previous = []
    while True:
        number, history, _ = chain[-1]
        parent = history.get('restored_revision', history.get('undo_revision'))
        if type(parent) is not int or not 0 <= parent < number:
            break
        file = project / 'history' / f'{parent}.json'
        try:
            saved = read_json(file)
        except (OSError, ValueError):
            break
        rows = _boundary_entries(saved)
        if saved.get('_boundary_grouping'):
            previous = rows
            break
        chain.append((parent, saved.get('_history', {}), rows))

    def row_key(entry):
        return json.dumps({key: value for key, value in entry.items() if key != BOUNDARY_BATCH}, sort_keys=True)

    for number, history, rows in reversed(chain):
        prior = defaultdict(deque)
        for item in previous:
            prior[row_key(item)].append(item.get(BOUNDARY_BATCH))
        append_start = len(previous)
        appended = (history.get('action') == 'apply_boundary_conditions' and len(rows) > append_start
                    and all(row_key(a) == row_key(b) for a, b in zip(previous, rows)))
        for item in rows:
            matches = prior[row_key(item)]
            if matches and (marker := matches.popleft()):
                item.setdefault(BOUNDARY_BATCH, marker)
        if appended:
            for first, equal in groupby(rows[append_start:], boundary_condition_law):
                batch = list(equal)
                names = [item.get('group') for item in batch]
                if (first.get('kind') in ('dirichlet', 'pressure') and len(batch) > 1
                        and all(isinstance(name, str) for name in names) and len(set(names)) == len(batch)):
                    marker = f'legacy-{number}-{append_start}'
                    for item in batch:
                        item.setdefault(BOUNDARY_BATCH, marker)
                append_start += len(batch)
        previous = rows
    return tuple((i, item[BOUNDARY_BATCH]) for i, item in enumerate(previous) if BOUNDARY_BATCH in item)


def _restore_boundary_grouping(project: Path, state: dict) -> dict:
    if not state.get('_boundary_grouping'):
        rows = _boundary_entries(state)
        if rows:
            markers = _legacy_boundary_markers(project, state['revision'], json.dumps(state.get('_history', {})),
                                               json.dumps(rows, sort_keys=True))
            for index, marker in markers:
                rows[index][BOUNDARY_BATCH] = marker
        state['_boundary_grouping'] = 1
    return state


def inspect_boundary_groups(state: dict) -> list[dict]:
    return [record for _, record in boundary_records(_boundary_entries(state))]


def store_state(project: Path, state: dict, *, action: str = 'save_case', restored: dict | None = None) -> None:
    history = project / 'history'
    history.mkdir(exist_ok=True)
    with PROJECT_LOCK, (history / '.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        previous = project_state(project)
        revision = previous['revision']
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Обновите её перед сохранением.',
                                'The case has changed. Refresh it before saving.'))
        old_case, new_case = previous.get('case') or {}, state.get('case') or {}
        if restored is None and not action.startswith('grain_configuration_'):
            _sync_grain_configurations(project, state, previous, action)
        changed = sorted(key for key in old_case.keys() | new_case.keys() if old_case.get(key) != new_case.get(key))
        undo_revision = revision if restored is None else restored.get('_history', {}).get('undo_revision')
        metadata = {'action': action, 'undo_revision': undo_revision, 'changed': changed}
        if restored is not None:
            metadata['restored_revision'] = restored['revision']
        current = {**state, 'revision': revision + 1, '_history': metadata}
        # A previous revision is published before its successor points to it.
        write_json(history / f'{revision}.json', previous)
        write_json(project / 'project.json', current)
        state.update(current)


def undo_revision(state: dict) -> int | None:
    return state.get('_history', {}).get('undo_revision')


def case_revisions(project: Path, limit: int = 12, before_revision: int | None = None) -> dict:
    if type(limit) is not int or not 1 <= limit <= 100:
        raise ValueError(tr('Предел должен быть от 1 до 100.', 'The limit must be between 1 and 100.'))
    if before_revision is not None and (type(before_revision) is not int or before_revision < 0):
        raise ValueError(tr('Укажите неотрицательный номер ревизии.', 'Specify a nonnegative revision.'))
    state = project_state(project)
    end = state['revision'] if before_revision is None else min(state['revision'], before_revision)
    entries = []
    paths = (path for path in (project / 'history').glob('*.json')
             if path.stem.isascii() and path.stem.isdecimal() and int(path.stem) < end)
    for path in sorted(paths, key=lambda item: int(item.stem), reverse=True)[:limit]:
        saved = read_json(path)
        metadata = saved.get('_history', {})
        entries.append({'revision': saved['revision'], 'mesh': saved['mesh'], 'source': saved.get('source'),
                        'action': metadata.get('action', 'legacy'), 'changed': metadata.get('changed', []),
                        'restored_revision': metadata.get('restored_revision')})
    return {'revision': state['revision'], 'mesh': state['mesh'], 'undo_revision': undo_revision(state),
            'last_action': state.get('_history', {}).get('action'), 'revisions': entries}


def undo_case(project: Path, revision: int, target_revision: int | None = None) -> dict:
    with PROJECT_LOCK:
        state = project_state(project)
        if type(revision) is not int or state['revision'] != revision:
            raise ValueError(tr('Постановка уже изменилась. Сначала обновите её ревизию.',
                                'The case has changed. Read the current revision first.'))
        target = undo_revision(state) if target_revision is None else target_revision
        if type(target) is not int or not 0 <= target < revision:
            raise ValueError(tr('Нет сохранённой ревизии для отката.', 'There is no saved revision to restore.'))
        path = project / 'history' / f'{target}.json'
        if not path.is_file():
            raise ValueError(tr('Снимок указанной ревизии не найден.', 'The requested revision snapshot was not found.'))
        restored = _restore_boundary_grouping(project, read_json(path))
        mesh = restored['mesh']
        if mesh and not within_project(project, mesh).is_file():
            raise ValueError(tr('Файл сетки сохранённой ревизии отсутствует.', 'The mesh file for the saved revision is missing.'))
        candidate = {**restored, 'revision': revision}
        store_state(project, candidate, action='undo_case', restored=restored)
        return {'revision': candidate['revision'], 'restored_revision': target, 'mesh': mesh,
                'undo_revision': undo_revision(candidate)}


def within_project(project: Path, relative: str) -> Path:
    path = (project / relative).resolve()
    if not path.is_relative_to(project):
        raise ValueError(tr('Файл должен находиться в каталоге проекта.', 'The file must be inside the project directory.'))
    return path


@lru_cache(maxsize=3)
def cached_mesh(path: Path, mtime_ns: int, with_volume_groups: bool) -> dict:
    return describe_mesh(path, with_volume_groups=with_volume_groups)


def mesh_data(project: Path, state: dict | None = None, *, with_volume_groups: bool = False) -> dict:
    state = state or project_state(project)
    if not state['mesh']:
        raise ValueError(tr('Импортируйте или создайте сетку.', 'Import or create a mesh.'))
    path = within_project(project, state['mesh'])
    return cached_mesh(path, path.stat().st_mtime_ns, with_volume_groups)


def _bunge_angles(values) -> tuple | None:
    if isinstance(values, (list, tuple)) and len(values) == 3:
        try:
            if all(type(angle) in (int, float) and math.isfinite(angle) for angle in values):
                return tuple(values)
        except OverflowError:
            pass
    return None


def _orientation_csv(project: Path, filename: str) -> dict:
    orientations = {}
    try:
        with within_project(project, filename).open(encoding='utf-8') as stream:
            if stream.readline().rstrip('\n') != BUNGE_HEADER:
                raise ValueError(tr(f'В таблице ориентаций {filename!r} нужен заголовок {BUNGE_HEADER}.',
                                    f'Orientation table {filename!r} needs the header {BUNGE_HEADER}.'))
            for number, line in enumerate(stream, 2):
                if line == '\n':
                    continue
                fields = line.replace(',', ' ').split()
                try:
                    name, *values = fields
                    angles = _bunge_angles([float(value) for value in values])
                except ValueError:
                    angles = None
                if angles is None:
                    raise ValueError(tr(f'Строка {number} таблицы {filename!r} должна содержать имя зерна и три конечных угла.',
                                        f'Line {number} of table {filename!r} must contain a grain name and three finite angles.'))
                if name in orientations:
                    raise ValueError(tr(f'Зерно «{name}» повторяется в таблице {filename!r}.',
                                        f'Grain "{name}" appears twice in table {filename!r}.'))
                orientations[name] = angles
    except (OSError, UnicodeError) as error:
        raise ValueError(tr(f'Не удалось прочитать таблицу ориентаций {filename!r}.',
                            f'Could not read orientation table {filename!r}.')) from error
    if not orientations:
        raise ValueError(tr(f'В таблице ориентаций {filename!r} нет строк зёрен.',
                            f'Orientation table {filename!r} contains no grain rows.'))
    return orientations


def grain_orientations(project: Path, case: dict, groups: list[str]) -> dict:
    materials = (case or {}).get('materials', {})
    orientations = {}
    if not groups or not isinstance(materials, dict):
        return orientations
    for name, material in materials.items():
        if not isinstance(material, dict):
            continue
        rules = material.get('groups')
        if rules is None:
            assigned = groups if len(materials) == 1 else [group for group in groups if group == name]
        elif isinstance(rules, list):
            assigned = [group for group in groups if any(
                group.startswith(rule[:-1]) if rule.endswith('*') else group == rule
                for rule in rules if isinstance(rule, str)
            )]
        else:
            continue
        orientation = material.get('orientation')
        if orientation is None and material.get('type') == 'crystal_plasticity':
            orientations.update((group, (0, 0, 0)) for group in assigned)
        elif isinstance(orientation, dict) and orientation.get('type') == 'euler_bunge':
            angles = _bunge_angles(orientation.get('angles'))
            if angles is not None:
                orientations.update((group, angles) for group in assigned)
            elif isinstance(orientation.get('file'), str):
                try:
                    table = _orientation_csv(project, orientation['file'])
                    orientations.update((group, table[group]) for group in assigned if group in table)
                except ValueError:
                    continue
    return orientations


def preview_grain(project: Path, state: dict) -> str | None:
    try:
        selection = read_json(project / 'preview-grain.json')
    except FileNotFoundError:
        return None
    return selection['group'] if selection.get('mesh') == state['mesh'] else None


def select_preview_grain(project: Path, revision: int, group: str | None) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        mesh = mesh_data(project, state)
        names = {item['name'] for item in mesh['groups'] if item['dimension'] == 3}
        if group is not None and group not in names:
            raise ValueError(tr(f'Зерна «{group}» нет в текущей сетке.', f'Grain "{group}" is absent from the current mesh.'))
        selection = {'mesh': state['mesh'], 'group': group}
        write_json(project / 'preview-grain.json', selection)
        return selection


def mesh_preview(project: Path) -> dict:
    state = project_state(project)
    mesh = mesh_data(project, state)
    groups = [group['name'] for group in mesh['groups'] if group['dimension'] == 3]
    orientations = grain_orientations(project, state['case'], groups)
    if not groups:
        return {**mesh, **surface_catalog(project, state, mesh)}
    mesh = mesh_data(project, state, with_volume_groups=True)
    return {**mesh, **surface_catalog(project, state, mesh), 'grain_orientations': orientations}


def mesh_section(project: Path, expected_mesh: str) -> dict:
    state = project_state(project)
    if not expected_mesh or state['mesh'] != expected_mesh:
        raise ValueError(tr('Сетка изменилась. Откройте сечение заново.',
                            'The mesh has changed. Open the section again.'))
    return section_mesh(within_project(project, expected_mesh))


def mesh_nodal_mass(project: Path, node_tag: int | None = None) -> dict:
    state = project_state(project)
    mesh = (state['case'] or {}).get('mesh', {})
    problem = mesh.get('problem_type')
    integration = mesh.get('default_integration')
    rule = integration.get('rule') if isinstance(integration, dict) else None
    density = mesh.get('density')
    node_mass = mesh.get('node_mass')
    if node_tag is not None and (type(node_tag) is not int or not 1 <= node_tag <= 2147483647):
        raise ValueError(tr('Введите допустимый номер узла Gmsh.', 'Enter a valid Gmsh node tag.'))
    if mesh.get('mass_from_dt') is True:
        lines = _solver_diagnostic(project, state['case'], '--inspect-mass', *([] if node_tag is None else [str(node_tag)]))
        for line in lines:
            if line.startswith('[fem_run] nodal_mass '):
                return json.loads(line.removeprefix('[fem_run] nodal_mass '))
        raise ValueError(tr('Решатель не вернул узловые массы.', 'The solver did not return nodal masses.'))
    mass_value = node_mass if 'node_mass' in mesh else density
    if not state['mesh'] or problem not in ('three_dimensional', 'plane_strain', 'plane_stress', 'axisymmetric') \
            or rule not in ('full', 'reduced') or not _finite_number(mass_value) or mass_value <= 0:
        raise ValueError(tr('Сохраните тип задачи, правило интегрирования и положительную плотность или массу узла.',
                            'Save the problem type, integration rule and a positive density or mass per node.'))
    return mass_report(within_project(project, state['mesh']), problem, rule, density, node_tag, node_mass)


def _saved_mesh_recipe(mesh: Path) -> dict:
    path = mesh.with_name('mesh_recipe.json')
    return read_json(path) if path.is_file() else {}


def _surface_partitions(recipe: dict, groups: list[dict]) -> dict[str, list[str]]:
    """Recover partition parents and their direct children from this mesh revision."""
    surfaces = {group['name'] for group in groups if group['dimension'] == 2}
    partitions = {}
    for step in recipe.get('mesh_edits', []):
        if step['operation'] == 'split_surface':
            parent = step['parameters']['group']
            children = [name for name in step['parameters']['names'] if name in surfaces]
            if parent in surfaces and children:
                partitions[parent] = children
    return partitions


def surface_catalog(project: Path, state: dict, info: dict) -> dict:
    """List selectable groups and parent-to-child mappings for Workbench and chat."""
    recipe = _saved_mesh_recipe(within_project(project, state['mesh']))
    partitions = _surface_partitions(recipe, info['groups'])
    duplicates = duplicate_surface_groups(info)
    if duplicates:
        protected = _mesh_references(state['case'] or {}) | _saved_surface_references(recipe)
        duplicates = {name: covering for name, covering in duplicates.items() if name not in protected}
    return {'groups': [group for group in info['groups']
                       if group['dimension'] != 2 or group['name'] not in partitions],
            'surface_partitions': partitions,
            'length_unit': _mesh_length_unit(recipe),
            'removable_surface_groups': duplicates}


def _mesh_length_unit(recipe: dict) -> str | None:
    # FreeCAD exports and STEP imports use millimetres. Generated and standalone MSH coordinates have no declared unit.
    return 'mm' if recipe.get('operation') == 'import_cad_mesh' else None


@lru_cache(maxsize=3)
def _cached_edge_lengths(path: Path, mtime_ns: int) -> dict | None:
    return element_edge_lengths(path)


def mesh_dimensions(project: Path) -> dict:
    state = project_state(project)
    info = mesh_data(project, state)
    path = within_project(project, state['mesh'])
    try:
        recipe = _saved_mesh_recipe(path)
    except (OSError, ValueError):
        recipe = {}
    if not isinstance(recipe, dict):
        recipe = {}
    bounds = info['bounds']
    return {
        'mesh_path': state['mesh'], 'length_unit': _mesh_length_unit(recipe),
        'element_types': info['types'],
        'bounds': {axis: {'min': bounds[i], 'max': bounds[i + 3], 'extent': bounds[i + 3] - bounds[i]}
                   for i, axis in enumerate('xyz')},
        'element_edge_lengths': _cached_edge_lengths(path, path.stat().st_mtime_ns),
        'minimum_cell_inradius': info.get('minimum_cell_inradius'),
        'target_element_size': recipe.get('mesh_size'),
    }


def current_cad_recipe(project: Path, state: dict) -> dict | None:
    if not state['mesh']:
        return None
    mesh = within_project(project, state['mesh'])
    recipe_path = mesh.with_name('mesh_recipe.json')
    if not recipe_path.is_file():
        return None
    try:
        recipe = read_json(recipe_path)
    except (OSError, ValueError):
        return None
    if isinstance(recipe, dict) and 'mesh_size' in recipe and (
        'steps' in recipe or recipe.get('operation') == 'import_cad_mesh'
    ):
        return recipe
    return None


def cad_meshing(project: Path, state: dict) -> dict | None:
    recipe = current_cad_recipe(project, state)
    if recipe is None:
        return None
    return {'mesh_size': recipe['mesh_size'], 'refinements': recipe.get('refinements', []),
            'grain_split': recipe.get('grain_split'), 'grains': recipe.get('grains'),
            'mesh_edits': recipe.get('mesh_edits', [])}


def default_case(mesh_path: str, info: dict) -> dict:
    dimension = info.get('dimension', 3)
    body_names = [group['name'] for group in info['groups'] if group['dimension'] == dimension] or ['body']
    face_names = [group['name'] for group in info['groups'] if group['dimension'] == dimension - 1]
    probes = []
    if 'ymax' in face_names:
        probes = [{'type': measure, 'name': name, 'node_set': 'ymax', 'component': 0}
                  for measure, name in [('displacement', 'u_top_x'), ('reaction', 'F_top_x')]]
    result = {
        'mesh': {'path': mesh_path, 'problem_type': 'three_dimensional' if dimension == 3 else 'plane_strain', 'density': 2.7,
                 'default_integration': {'rule': 'reduced' if SIMPLEX_NAMES.intersection(info.get('types', {})) else 'full'}},
        'materials': {name: {'type': 'crystal_plasticity', 'params': {
            'c11': 107300.0, 'c12': 60900.0, 'c44': 48300.0, 'eta': 5.0, 'p': 2.0,
            'h0': 534.0, 'tau0': 60.0, 'taus': 108.0, 'q': 1.4,
        }} for name in body_names},
        'boundary_conditions': {
            'amplitudes': {'ramp': {'type': 'ramp', 't0': 0.0, 't1': 0.01, 'v0': 0.0, 'v1': 1.0}},
            'boundary': [],
        },
        'time': {'dt': 0.00002, 't_end': 0.01, 'damping': 10.0},
        'output': {'directory': '.', 'stem': 'result', 'every_n_steps': 50,
                   'fields': ['cauchy_stress', 'von_mises', 'mean_odqvist']},
    }
    if probes:
        result['probes'] = {'csv': 'probes.csv', 'every_n_steps': 50, 'fields': probes}
    if len(body_names) > 1:
        result['output']['fields'].append('region_id')
    if (radius := info.get('minimum_cell_inradius', 0)) > 0:
        # Initial elastic estimate for the cubic template. The largest elastic eigenvalue
        # bounds wave speed in any crystal orientation; small/sliver cells limit the step.
        params = result['materials'][body_names[0]]['params']
        stiffness = max(params['c11'] + 2 * params['c12'], params['c11'] - params['c12'], 2 * params['c44'])
        wave_speed = math.sqrt(stiffness / result['mesh']['density'])
        elastic_dt = float(f'{0.75 * radius / wave_speed:.2g}')
        result['time']['dt'] = min(result['time']['dt'], elastic_dt)
    return result


VOXEL_PATCH_FACES = ('left', 'right', 'ymin', 'ymax', 'zmin', 'zmax')


def _voxel_shear_patch_case(mesh_path: str, info: dict, side: float, divisions: int) -> dict:
    """Use the verified crystal simple-shear input with the affine displacement on all six faces."""
    case = default_case(mesh_path, info)
    for material in case['materials'].values():
        material['params']['c44'] = 28300.0
    times = (i / 500 for i in range(501))
    fixed = {'kind': 'dirichlet', 'fix': ['y', 'z'], 'value': 0.0, BOUNDARY_BATCH: uuid.uuid4().hex}
    motion = {'kind': 'dirichlet', 'fix': ['x'], 'value': 0.02 * side, 'amplitude': 'shear',
              'coordinate_scale': {'axis': 'y', 'origin': 0.0, 'length': side}, BOUNDARY_BATCH: uuid.uuid4().hex}
    case['boundary_conditions'] = {
        'amplitudes': {'shear': {'type': 'table', 'points': [[t, t**3 * (10 + t * (-15 + 6 * t))] for t in times]}},
        'boundary': [{**law, 'group': name} for law in (fixed, motion) for name in VOXEL_PATCH_FACES],
    }
    # Keep the verified dt at 0.1 mesh units and scale down for smaller cells.
    case['time'] = {'dt': min(0.0002, 0.002 * (side / divisions)), 't_end': 1.3, 'damping': 10.0}
    if 'region_id' not in case['output']['fields']:
        case['output']['fields'].append('region_id')
    case['probes']['fields'].extend(
        {'type': 'reaction', 'name': f'F_{name}_{axis}', 'node_set': name, 'component': component}
        for name in ('left', 'right') for component, axis in enumerate('xyz'))
    return case


def copy_auxiliary(case: dict, base: Path, staging: Path, destination: Path) -> None:
    attachments = []
    for material in case.get('materials', {}).values():
        orientation = material.get('orientation', {})
        if orientation.get('type') == 'euler_bunge' and 'file' in orientation:
            attachments.append((orientation, 'file'))
        if material.get('type') == 'mct' and 'config_path' in material.get('params', {}):
            attachments.append((material['params'], 'config_path'))
    for index, (obj, key) in enumerate(attachments):
        source = (base / obj[key]).resolve()
        filename = f'{index}-{source.name}'
        shutil.copyfile(source, staging / filename)
        obj[key] = str(destination / filename)


def axis_rotation_bunge(axis: str, angle: float) -> list[float]:
    # Active rotation from crystal axes to laboratory axes, Rz(phi1) Rx(Phi) Rz(phi2).
    return {'x': [0, angle, 0], 'y': [math.pi / 2, angle, -math.pi / 2], 'z': [angle, 0, 0]}[axis]


def _assign_cad_grain_orientations(case: dict, generated: dict, staging: Path, orientation_path: Path,
                                  material_name: str) -> None:
    split = generated['grain_split']
    material = next(iter(case['materials'].values()))
    angle = axis_rotation_bunge(split['rotation_axis'], split['angle_rad'])
    with (staging / orientation_path.name).open('w', encoding='utf-8', newline='') as stream:
        table = csv.writer(stream)
        table.writerow(('group', 'phi1', 'Phi', 'phi2'))
        for grain in generated['grains']:
            grain['angles_bunge_rad'] = angle if grain['side'] == split['rotated_side'] else [0, 0, 0]
            table.writerow((grain['group'], *grain['angles_bunge_rad']))
    case['materials'] = {material_name: {**material, 'groups': [grain['group'] for grain in generated['grains']],
        'orientation': {'type': 'euler_bunge', 'file': str(orientation_path)}}}
    if 'region_id' not in case['output'].setdefault('fields', []):
        case['output']['fields'].append('region_id')


def _volume_names(info: dict) -> list[str]:
    return [group['name'] for group in info['groups'] if group['dimension'] == 3] or ['body']


def _case_dimension(case: dict) -> int:
    return 2 if case['mesh'].get('problem_type') in ('plane_strain', 'plane_stress', 'axisymmetric') else 3


def _finite_number(value) -> bool:
    try:
        return type(value) in (float, int) and math.isfinite(value)
    except OverflowError:
        return False


def _validate_material_parameters(materials: dict) -> list[str]:
    issues = []
    flags = ('preserve_plastic_volume', 'use_elastic_slip_geometry')
    for name, material in materials.items():
        kind = material['type']
        params = material.get('params')
        if not isinstance(params, dict):
            issues.append(tr(f'Задайте параметры материала «{name}».', f'Set the parameters for material "{name}".'))
        elif kind in ('crystal_plasticity', 'neo_hookean'):
            required = CrystalParameters.model_fields if kind == 'crystal_plasticity' else ('mu', 'k')
            invalid = [key for key in required if not _finite_number(params.get(key))]
            if kind == 'crystal_plasticity':
                invalid.extend(key for key in flags if key in params and type(params[key]) is not bool)
                invalid.extend(sorted(params.keys() - set(required) - set(flags)))
            if invalid:
                keys = ', '.join(invalid)
                issues.append(tr(f'Проверьте параметры материала «{name}»: {keys}.',
                                 f'Check the parameters for material "{name}": {keys}.'))
        elif kind == 'mct':
            path = params.get('config_path')
            if not isinstance(path, str) or not path.strip():
                issues.append(tr(f'Укажите путь к JSON модели MCT для материала «{name}».',
                                 f'Provide the MCT model JSON path for material "{name}".'))
        else:
            issues.append(tr(f'Неизвестный тип материала «{name}»: {kind}.', f'Unknown type for material "{name}": {kind}.'))
    return issues


def _material_owners(materials: dict, groups: list[str]) -> dict[str, str]:
    strict = any('groups' in item or (isinstance(item.get('orientation'), dict) and 'file' in item['orientation'])
                 for item in materials.values())
    if len(materials) == 1:
        name, material = next(iter(materials.items()))
        if 'groups' not in material and (groups or not strict):
            return dict.fromkeys(groups, name)
    if not groups:
        raise ValueError(tr('Для привязки материалов нужны физические группы элементов.',
                            'Material binding requires physical element groups.'))
    owners = {}
    for name, material in materials.items():
        rules = material.get('groups', [name])
        if not isinstance(rules, list) or not rules or any(not isinstance(rule, str) or not rule for rule in rules):
            raise ValueError(tr(f'Задайте непустой список групп для материала «{name}».',
                                f'Specify a nonempty group list for material "{name}".'))
        for rule in rules:
            if 'groups' in material and '*' in rule[:-1]:
                raise ValueError(tr(f'В правиле «{rule}» звёздочка допустима только в конце.',
                                    f'Rule "{rule}" allows an asterisk only at the end.'))
            if 'groups' in material and rule.endswith('*'):
                matches = [group for group in groups if group.startswith(rule[:-1])]
            else:
                matches = [group for group in groups if group == rule]
            if strict and not matches:
                raise ValueError(tr(f'Правило «{rule}» материала «{name}» не соответствует ни одной группе.',
                                    f'Rule "{rule}" of material "{name}" matches no group.'))
            for group in matches:
                if owners.setdefault(group, name) != name:
                    raise ValueError(tr(f'Группа «{group}» назначена нескольким материалам.',
                                        f'Group "{group}" is assigned to multiple materials.'))
    missing = ', '.join(sorted(set(groups) - owners.keys()))
    if missing:
        raise ValueError(tr(f'Материал отсутствует для групп {missing}.', f'Missing materials for groups {missing}.'))
    return owners


def _validate_material_orientations(project: Path, materials: dict, owners: dict) -> list[str]:
    issues = []
    for name, material in materials.items():
        misplaced = sorted(material.keys() & ORIENTATION_KEYS)
        if misplaced:
            fields = ', '.join(misplaced)
            paths = ', '.join(f'orientation.{key}' for key in misplaced)
            issues.append(tr(f'Материал «{name}»: поля {fields} задаются внутри orientation ({paths}).',
                             f'Material "{name}": fields {fields} belong inside orientation ({paths}).'))
        if 'orientation' not in material:
            continue
        orientation = material['orientation']
        if not isinstance(orientation, dict):
            issues.append(tr(f'Ориентация материала «{name}» должна быть объектом.',
                             f'Material "{name}" orientation must be an object.'))
            continue
        if orientation.get('type') == 'cylindrical':
            axis = orientation.get('axis')
            vector = _bunge_angles(axis)
            if axis not in ('X', 'Y', 'Z', 'x', 'y', 'z') and not (vector and any(vector)):
                issues.append(tr(f'Задайте ось цилиндрической ориентации материала «{name}».',
                                 f'Provide the cylindrical orientation axis for material "{name}".'))
            if 'origin' in orientation and _bunge_angles(orientation['origin']) is None:
                issues.append(tr(f'Задайте три координаты начала для материала «{name}».',
                                 f'Provide three origin coordinates for material "{name}".'))
            continue
        if orientation.get('type') != 'euler_bunge':
            issues.append(tr(f'Неизвестный тип ориентации материала «{name}».',
                             f'Unknown orientation type for material "{name}".'))
            continue
        if 'angles' in orientation and 'file' not in orientation and _bunge_angles(orientation['angles']) is not None:
            continue
        filename = orientation.get('file')
        if 'angles' in orientation or not isinstance(filename, str) or not filename:
            issues.append(tr(f'Для материала «{name}» задайте три угла Бунге или один файл ориентаций.',
                             f'Provide three Bunge angles or one orientation file for material "{name}".'))
            continue
        try:
            rows = _orientation_csv(project, filename)
        except ValueError as error:
            issues.append(str(error))
            continue
        owned = {group for group, owner in owners.items() if owner == name}
        extra, missing = sorted(rows.keys() - owned), sorted(owned - rows.keys())
        if extra:
            labels = ', '.join(extra)
            issues.append(tr(f'В таблице ориентаций материала «{name}» есть чужие зёрна: {labels}.',
                             f'The orientation table of material "{name}" contains groups it does not own: {labels}.'))
        if missing:
            labels = ', '.join(missing)
            issues.append(tr(f'В таблице ориентаций материала «{name}» нет строк для зёрен: {labels}.',
                             f'The orientation table of material "{name}" lacks rows for: {labels}.'))
    return issues


def _split_shared_orientation_tables(project: Path, case: dict, info: dict) -> Path | None:
    materials = case.get('materials')
    if not isinstance(materials, dict) or not materials or not all(isinstance(item, dict) for item in materials.values()):
        return None
    by_file = {}
    for name, material in materials.items():
        orientation = material.get('orientation')
        if not isinstance(orientation, dict) or orientation.get('type') != 'euler_bunge' or 'angles' in orientation:
            continue
        filename = orientation.get('file')
        if isinstance(filename, str) and filename:
            by_file.setdefault(within_project(project, filename), []).append(name)
    if all(len(names) < 2 for names in by_file.values()):
        return None

    dimension = _case_dimension(case)
    owners = _material_owners(materials, [g['name'] for g in info['groups'] if g['dimension'] == dimension])
    tables = {}
    for path, names in by_file.items():
        if len(names) < 2:
            continue
        table = _orientation_csv(project, str(path.relative_to(project)))
        # A shared table can be partitioned when it covers exactly these materials.
        if table.keys() != {group for group, owner in owners.items() if owner in names}:
            continue
        for name in names:
            tables[name] = {group: angles for group, angles in table.items() if owners[group] == name}
    if not tables:
        return None

    destination = project / 'inputs' / uuid.uuid4().hex
    wrote_files = False
    with tempfile.TemporaryDirectory(prefix='.orientations-', dir=destination.parent) as temp:
        staging = Path(temp)
        for index, (name, table) in enumerate(tables.items(), 1):
            if len(table) == 1:
                orientation = {'type': 'euler_bunge', 'angles': list(next(iter(table.values())))}
            else:
                filename = f'orientations-{index}.csv'
                with (staging / filename).open('w', encoding='utf-8', newline='') as stream:
                    stream.write(BUNGE_HEADER + '\n')
                    csv.writer(stream).writerows((group, *angles) for group, angles in table.items())
                orientation = {'type': 'euler_bunge', 'file': str((destination / filename).relative_to(project))}
                wrote_files = True
            materials[name]['orientation'] = orientation
        if wrote_files:
            staging.rename(destination)
    return destination if wrote_files else None


def _assign_inclusion(case: dict, old_names: list[str], group: str, inclusion: InclusionMaterial) -> None:
    materials = case.get('materials')
    if not isinstance(materials, dict) or not materials or not all(isinstance(item, dict) for item in materials.values()):
        raise ValueError(tr('Сначала задайте материал основной детали.', 'Specify the material of the main part first.'))
    if inclusion.name in materials:
        raise ValueError(tr('Имя материала уже занято. Введите новое имя.',
                            'The material name is already in use. Enter a new name.'))
    owners = _material_owners(materials, old_names)
    bindings = {}
    for name, material in materials.items():
        owned = [region for region, owner in owners.items() if owner == name]
        if not owned:
            raise ValueError(tr(f'Материал «{name}» не используется. Привяжите его к группе или удалите.',
                                f'Material "{name}" is unused. Assign it to a group or remove it.'))
        bindings[name] = {**material, 'groups': owned}
    bindings[inclusion.name] = {
        'type': 'crystal_plasticity',
        'groups': [group],
        'params': inclusion.params.model_dump(mode='json'),
        'orientation': {'type': 'euler_bunge', 'angles': inclusion.angles},
    }
    case['materials'] = bindings
    fields = case['output'].setdefault('fields', [])
    if 'region_id' not in fields:
        fields.append('region_id')


def _mesh_references(case: dict) -> set[str]:
    referenced = {item['group'] for item in _boundary_entries({'case': case}) if isinstance(item.get('group'), str)}
    probes = case.get('probes')
    fields = probes.get('fields') if isinstance(probes, dict) else None
    if isinstance(fields, list):
        referenced.update(item['node_set'] for item in fields
                          if isinstance(item, dict) and isinstance(item.get('node_set'), str))
    return referenced


def _saved_surface_references(recipe: dict) -> set[str]:
    names = {name for rule in recipe.get('refinements', []) for name in rule.get('groups', [])}
    for step in recipe.get('mesh_edits', []):
        if step['operation'] in ('split_surface', 'cut'):
            params = step['parameters']
            names.add(params['group'])
            names.update(params.get('names', []))
    return names


def _check_mesh_references(case: dict, info: dict) -> None:
    names = {group['name'] for group in info['groups']}
    missing = _mesh_references(case) - names
    if missing:
        labels = ', '.join(sorted(missing))
        raise ValueError(tr(f'Правка удаляет группы, используемые в ГУ или пробах: {labels}.',
                            f'The edit removes groups referenced by BCs or probes: {labels}.'))


def _cut_reference_changes(case: dict, info: dict, reassignments: dict) -> list[dict]:
    groups = {group['name'] for group in info['groups']}
    faces = {group['name'] for group in info['groups'] if group['dimension'] == 2}
    affected = []
    for kind, field, entries in (
        ('boundary_condition', 'group', case.get('boundary_conditions', {}).get('boundary', [])),
        ('probe', 'node_set', case.get('probes', {}).get('fields', [])),
    ):
        for index, entry in enumerate(entries, start=1):
            group = entry.get(field)
            if group is None or group in groups:
                continue
            reference = {'kind': kind, 'index': index, 'group': group}
            reference.update({'name': entry.get('name')} if kind == 'probe' else {'condition': entry.get('kind')})
            if group in reassignments:
                destination = reassignments[group]
                entry[field] = reference['new_group'] = destination
            affected.append(reference)
    if reassignments.keys() - {item['group'] for item in affected} or set(reassignments.values()) - faces:
        raise ValueError(tr('Для переноса укажите затронутую группу среза и существующую группу граней после среза.',
                            'Reassign references from an affected group to an existing surface group after the cut.'))
    return affected


def _write_grain_material(case: dict, orientations: dict, names: list[str], staging: Path, relative: Path,
                          *, include_region_field: bool = True) -> None:
    materials = case['materials']
    properties = [{key: value for key, value in item.items() if key not in ('groups', 'orientation')}
                  for item in materials.values()]
    if not properties or properties[0].get('type') != 'crystal_plasticity' or any(
        other != properties[0] for other in properties[1:]
    ):
        raise ValueError(tr('Для этой операции нужен один общий материал кристаллопластичности.',
                            'This operation requires one shared crystal-plasticity material.'))
    if any(any(character.isspace() or character == ',' for character in name) for name in names):
        raise ValueError(tr('Для таблицы ориентаций имена зёрен должны быть без пробелов и запятых.',
                            'Grain names used in the orientation table must contain no spaces or commas.'))
    with (staging / relative.name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('group', 'phi1', 'Phi', 'phi2'))
        writer.writerows((name, *orientations.get(name, (0, 0, 0))) for name in names)
    material_name = next(iter(materials))
    case['materials'] = {material_name: {**properties[0], 'groups': names,
                         'orientation': {'type': 'euler_bunge', 'file': str(relative)}}}
    if include_region_field:
        fields = case['output'].setdefault('fields', [])
        if 'region_id' not in fields:
            fields.append('region_id')


MESH_EDIT_SPECS = {'partition': MeshGrains, 'repartition': MeshGrains, 'add': AddGrains, 'cut': SineCut, 'inclusion': InclusionShape,
                   'subdivide': CadModel, 'split_surface': SurfacePartition,
                   'remove_duplicate_surface_group': RemoveDuplicateSurface}


def _edit_mesh_file(source: Path, destination: Path, operation: str, spec: CadModel) -> dict:
    if operation == 'subdivide':
        return subdivide_hex8(source, destination)
    if isinstance(spec, SurfacePartition):
        return partition_surface(source, destination, spec)
    if isinstance(spec, RemoveDuplicateSurface):
        return remove_duplicate_surface_group(source, destination, spec.group)
    return edit_hex_mesh(source, destination, operation, spec)


def _replay_mesh_edits(mesh_file: Path, steps: list[dict]) -> tuple[dict, dict]:
    orientations = {}
    summary = {}
    edited = mesh_file.with_name('edited.msh')
    for step in steps:
        operation = step['operation']
        spec = MESH_EDIT_SPECS[operation].model_validate(step['parameters'])
        result = _edit_mesh_file(mesh_file, edited, operation, spec)
        orientations.update(result.pop('new_orientations', {}))
        if 'grains' in summary:
            result.setdefault('grains', summary['grains'])
        summary = result
        edited.replace(mesh_file)
    return summary, orientations


def replace_input(project: Path, operation: str, args: dict, *, preserve_case: bool = False,
                  assign_cad_grains: bool = False, protect_cad: bool = False,
                  protect_grain_mesh: bool = False,
                  mesh_edits: list[dict] | None = None) -> dict | None:
    with PROJECT_LOCK:
        existing = project_state(project)
        generates_grains = (operation == 'generate_mesh' and args.get('shape') == 'polycrystal'
                            or operation == 'generate_cad_mesh' and (args.get('grains') or args.get('grain_split')))
        if protect_grain_mesh and generates_grains and existing['mesh']:
            raise ValueError(tr('В проекте уже есть сетка. Для разбиения существующей сетки Hex8 на зёрна используйте repartition_mesh_grains. '
                                'Для явно запрошенной замены сетки передайте replace_active_mesh=true.',
                                'The project already has a mesh. Use repartition_mesh_grains for the active Hex8 mesh. '
                                'For an explicitly requested remesh, pass replace_active_mesh=true.'))
        if operation == 'prepare_voxel_shear_patch' and args['revision'] != existing['revision']:
            raise ValueError(tr('Постановка изменилась. Вызовите inspect_case перед построением патч-теста.',
                                'The case has changed. Inspect it again before preparing the patch test.'))
        if protect_cad and current_cad_recipe(project, existing) is not None:
            raise ValueError(tr('В проекте активна CAD-деталь. Для двух зёрен используй split_cad_grains, для сгущения — refine_cad_mesh. '
                                'Заменяй геометрию через replace_active_cad=true только по явной просьбе пользователя.',
                                'The active project contains a CAD part. Use split_cad_grains for two grains or refine_cad_mesh for local refinement. '
                                'Set replace_active_cad=true only when the user explicitly requests replacement geometry.'))
        case = existing['case'] if preserve_case else None
        previous = mesh_data(project, existing) if preserve_case else None
        if operation == 'import_case':
            source = Path(args['path']).expanduser().resolve()
            case = read_json(source)
            mesh = case.get('mesh') if isinstance(case, dict) else None
            if not isinstance(mesh, dict) or not isinstance(mesh.get('path'), str):
                raise ValueError(tr('В JSON требуется mesh.path.', 'The JSON must contain mesh.path.'))
            source_mesh = source.parent / mesh['path']
        elif operation == 'import_mesh':
            source_mesh = Path(args['path']).expanduser().resolve()
            if not source_mesh.is_file():
                raise ValueError(tr('Файл сетки не найден.', 'The mesh file was not found.'))
        elif operation == 'import_cad_mesh':
            cad_source = Path(args['path']).expanduser()
            if cad_source.suffix.lower() not in ('.fcstd', '.step', '.stp') or not cad_source.is_file():
                raise ValueError(tr('Выберите существующий файл FreeCAD (.FCStd) или STEP (.step, .stp).',
                                    'Choose an existing FreeCAD (.FCStd) or STEP (.step, .stp) file.'))
        with tempfile.TemporaryDirectory(prefix='.mesh-', dir=project / 'inputs') as temporary:
            staging = Path(temporary)
            input_dir = project / 'inputs' / uuid.uuid4().hex
            mesh_file = staging / 'mesh.msh'
            generated = None
            mesh_grain_updates = {}
            if operation in ('cube', 'prepare_voxel_shear_patch'):
                gmsh = command_path(load_settings()['gmsh'], 'Gmsh')
                count = args['divisions']
                if isinstance(count, bool) or not isinstance(count, int):
                    raise ValueError(tr('Введите целое число элементов вдоль оси.', 'Enter a whole number of elements along each axis.'))
                side = float(args['size'])
                patch = operation == 'prepare_voxel_shear_patch'
                info = generate_cube(gmsh, mesh_file, side, count, shear_patch=patch)
                if patch:
                    cuts = args['after_layers']
                    regions = [{'group': 'body', 'elements': info['elements']}]
                    if cuts:
                        names = [f'grain_{index:04d}' for index in range(1, len(cuts) + 2)]
                        partitioned = staging / 'partitioned.msh'
                        regions = partition_voxel_layers(mesh_file, partitioned, args['layer_axis'], cuts, names)
                        partitioned.replace(mesh_file)
                        info = describe_mesh(mesh_file)
                    generated = {'shape': 'voxel_shear_patch', 'nodes': info['nodes'], 'elements': info['elements'],
                                 'element_type': 'Hex8', 'edge_length': side / count, 'regions': regions,
                                 'boundary_groups': [g['name'] for g in info['groups'] if g['dimension'] == 2]}
            elif operation in ('generate_mesh', 'generate_cad_mesh', 'import_cad_mesh'):
                geometry = {}
                if operation == 'generate_cad_mesh':
                    recipe = CadRecipe.model_validate(args)
                    info, quality, mesh_size, geometry = generate_cad(mesh_file, recipe)
                    geometry['cad_path'] = str(input_dir / 'geometry.brep')
                    saved_recipe = recipe.model_dump(mode='json', exclude_none=True)
                    shape, volume_count = 'cad', 1
                elif operation == 'import_cad_mesh':
                    options = CadMeshOptions.model_validate({key: value for key, value in args.items() if key != 'path'})
                    source_file = staging / ('source' + cad_source.suffix.lower())
                    shutil.copyfile(cad_source, source_file)
                    info, quality, mesh_size, geometry = mesh_imported_cad(source_file, mesh_file, options)
                    geometry['cad_path'] = str(input_dir / 'geometry.brep')
                    geometry['source_path'] = str(input_dir / source_file.name)
                    original_name = existing.get('source', cad_source.name) if preserve_case else cad_source.name
                    saved_recipe = {'operation': operation, 'source': source_file.name, 'original_name': original_name,
                                    **options.model_dump(mode='json', exclude_none=True)}
                    shape, volume_count = 'cad_import', 1
                else:
                    info, names, quality, mesh_size = generate_part(mesh_file, args)
                    saved_recipe = args
                    shape, volume_count = args['shape'], len(names)
                if 'grain_split' in geometry:
                    saved_recipe['grain_split'] = geometry['grain_split']
                    volume_count = len(geometry['grains'])
                partition = saved_recipe.get('grains') if shape in ('cad', 'cad_import') else None
                if partition and 'grain_split' in geometry:
                    raise ValueError(tr('Выберите один способ разбиения: плоскость или случайные зёрна.',
                                        'Use either a planar split or seeded grains for the initial partition.'))
                steps = ([{'operation': 'partition', 'parameters': partition}] if partition else []) + (mesh_edits or [])
                if steps:
                    result, mesh_grain_updates = _replay_mesh_edits(mesh_file, steps)
                    info = describe_mesh(mesh_file)
                    volume_count = len(_volume_names(info))
                    geometry['mesh_edit'] = result
                    if 'grains' in result:
                        geometry['grains'] = result['grains']
                if mesh_edits:
                    saved_recipe['mesh_edits'] = mesh_edits
                partitions = _surface_partitions(saved_recipe, info['groups'])
                generated = {'shape': shape, 'nodes': info['nodes'], 'elements': info['elements'],
                             'element_type': 'Hex8', 'mesh_size': mesh_size, 'minimum_scaled_jacobian': quality,
                             'boundary_groups': [g['name'] for g in info['groups']
                                                 if g['dimension'] == 2 and g['name'] not in partitions],
                             'volume_count': volume_count, **geometry}
                write_json(staging / 'mesh_recipe.json', {**saved_recipe, 'mesh_size': mesh_size})
            else:
                info = import_mesh(source_mesh, mesh_file)
            if preserve_case:
                def face_groups(data):
                    if assign_cad_grains or mesh_edits:
                        # The CAD split verifies that each original exterior face is
                        # covered by its fragments. Those fragments have new entity tags.
                        return {group['name'] for group in data['groups'] if group['dimension'] == 2}
                    return {face['entity']: set(face['groups']) for face in data['surface']}
                previous_faces, updated_faces = face_groups(previous), face_groups(info)
                if previous_faces != updated_faces:
                    raise ValueError(tr('Не удалось сохранить привязку групп к граням. Активная сетка сохранена.',
                                        'Could not preserve the mapping of groups to faces. The active mesh was kept.'))
            mesh_path = str((input_dir / mesh_file.name).relative_to(project))
            if operation == 'prepare_voxel_shear_patch':
                case = _voxel_shear_patch_case(mesh_path, info, side, count)
            elif case is None:
                case = default_case(mesh_path, info)
            else:
                case['mesh']['path'] = mesh_path
                if mesh_edits:
                    _check_mesh_references(case, info)
                    if set(_volume_names(previous)) != set(_volume_names(info)):
                        raise ValueError(tr('Перестроение изменило набор зёрен. Активная сетка сохранена.',
                                            'Remeshing changed the set of grains. The active mesh was kept.'))
                if operation == 'import_case':
                    copy_auxiliary(case, source.parent, staging, input_dir.relative_to(project))
            if generated and generated['shape'] == 'polycrystal':
                material = next(iter(case['materials'].values()))
                orientation = str((input_dir / 'orientations.csv').relative_to(project))
                case['materials'] = {'body': {**material, 'groups': ['grain_*'],
                    'orientation': {'type': 'euler_bunge', 'file': orientation}}}
                case['output']['fields'].append('region_id')
                generated['orientation_csv'] = str(project / orientation)
            if mesh_grain_updates and not preserve_case:
                orientation = (input_dir / 'orientations.csv').relative_to(project)
                _write_grain_material(case, mesh_grain_updates, _volume_names(info), staging, orientation)
                generated['orientation_csv'] = str(project / orientation)
            elif generated and 'grain_split' in generated and (assign_cad_grains or not preserve_case):
                material_name = next(iter(case['materials'])) if preserve_case else 'body'
                orientation = (input_dir / 'orientations.csv').relative_to(project)
                _assign_cad_grain_orientations(case, generated, staging, orientation, material_name)
                generated['orientation_csv'] = str(project / orientation)
            staging.rename(input_dir)
        if preserve_case:
            source_label = existing.get('source', 'CAD')
        elif generated and operation != 'import_cad_mesh':
            source_label = 'Gmsh · ' + generated['shape']
        else:
            source_label = Path(args.get('path', 'Куб Gmsh')).name
        existing.update(mesh=mesh_path, case=case, source=source_label)
        try:
            action = ('split_cad_grains' if assign_cad_grains else 'refine_cad_mesh') if preserve_case else operation
            store_state(project, existing, action=action)
        except Exception:
            shutil.rmtree(input_dir)
            raise
        if generated:
            return {**generated, 'mesh_path': str(project / mesh_path), 'revision': existing['revision']}
        return None


def _cad_source(project: Path, mesh: Path, recipe: dict) -> Path | None:
    if recipe.get('operation') == 'import_cad_mesh':
        return within_project(project, str(mesh.parent / recipe['source']))
    return None


def _rebuild_cad(project: Path, state: dict, recipe: dict, *, assign_cad_grains: bool = False) -> dict:
    source = _cad_source(project, Path(state['mesh']), recipe)
    operation = recipe.pop('operation', 'generate_cad_mesh')
    edits = recipe.pop('mesh_edits', [])
    if source is not None:
        recipe.pop('source')
        recipe.pop('original_name', None)
        recipe['path'] = str(source)
    return replace_input(project, operation, recipe, preserve_case=True, assign_cad_grains=assign_cad_grains, mesh_edits=edits)


def refine_cad_mesh(project: Path, refinements: list | None, revision: int, mesh_size: float | None = None) -> dict:
    with PROJECT_LOCK:
        state = project_state(project)
        if state['revision'] != revision:
            raise ValueError(tr('Постановка уже изменилась. Обновите её перед перестроением сетки.',
                                'The case has changed. Refresh it before remeshing.'))
        recipe = current_cad_recipe(project, state)
        if recipe is None:
            raise ValueError(tr('Для сгущения нужна сетка, построенная из CAD-модели или CAD-рецепта.',
                                'Refinement requires a mesh built from a CAD model or CAD recipe.'))
        if refinements is None and mesh_size is None:
            raise ValueError(tr('Укажите общий размер элемента или правила сгущения.',
                                'Specify a global mesh size or refinement rules.'))
        if refinements is not None:
            recipe['refinements'] = refinements
        if mesh_size is not None:
            recipe['mesh_size'] = mesh_size
        return _rebuild_cad(project, state, recipe)


def split_cad_grains(project: Path, request: CadGrainSplit, revision: int) -> dict:
    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Обновите её перед разрезом.',
                                'The case has changed. Refresh it before splitting the geometry.'))
        recipe = current_cad_recipe(project, state)
        if recipe is None:
            raise ValueError(tr('Нужна активная CAD-сетка с сохранённым исходником или рецептом.',
                                'An active CAD mesh with a saved source or recipe is required.'))
        if recipe.get('grains') or any(step['operation'] not in ('split_surface', 'remove_duplicate_surface_group')
                                       for step in recipe.get('mesh_edits', [])):
            raise ValueError(tr('Активная сетка уже содержит правки зёрен или вырезы. Используйте add_mesh_grains для добавления зёрен.',
                                'The active mesh already has grain edits or cuts. Use add_mesh_grains to add grains.'))
        case = state['case']
        materials = case.get('materials', {}) if case else {}
        if len(materials) != 1 or next(iter(materials.values())).get('type') != 'crystal_plasticity':
            raise ValueError(tr('Для разделения на два зерна нужен один материал кристаллопластичности.',
                                'A two-grain split requires one crystal-plasticity material.'))
        old_volumes = {group['name'] for group in mesh_data(project, state)['groups'] if group['dimension'] == 3}
        removed = old_volumes - {'grain_negative', 'grain_positive'}
        if (any(probe.get('node_set') in removed for probe in case.get('probes', {}).get('fields', []))
                or any(bc.get('group') in removed for bc in case.get('boundary_conditions', {}).get('boundary', []))):
            raise ValueError(tr('Старая объёмная группа используется в ГУ или пробах. Выберите внешнюю группу для этой ссылки.',
                                'A condition or probe references a replaced volume group. Select an exterior group for that reference.'))
        recipe['grain_split'] = request.model_dump(mode='json', exclude_none=True)
        return _rebuild_cad(project, state, recipe, assign_cad_grains=True)


def edit_active_mesh(project: Path, revision: int, operation: str, parameters: dict, *,
                     inclusion_material: InclusionMaterial | None = None, preview: bool = False,
                     reassign_references: dict[str, str] | None = None) -> dict:
    spec = MESH_EDIT_SPECS[operation].model_validate(parameters)
    with PROJECT_LOCK:
        state = project_state(project)
        if state['revision'] != revision:
            raise ValueError(tr('Активная постановка изменилась. Вызовите inspect_case перед повтором.',
                                'The active case has changed. Call inspect_case before retrying.'))
        if not state['mesh']:
            raise ValueError(tr('Сначала создайте или импортируйте объёмную сетку Hex8.',
                                'Create or import a 3D Hex8 mesh first.'))
        source = within_project(project, state['mesh'])
        recipe = _saved_mesh_recipe(source)
        old_info = mesh_data(project, state)
        partitions = _surface_partitions(recipe, old_info['groups'])
        if isinstance(spec, SurfacePartition) and spec.group in partitions:
            raise ValueError(tr('Эта грань уже разделена. Выберите один из её участков.',
                                'This face is already split. Choose one of its parts.'))
        old_names = _volume_names(old_info)
        case = state['case']
        if isinstance(spec, RemoveDuplicateSurface) and spec.group in (_mesh_references(case) | _saved_surface_references(recipe)):
            raise ValueError(tr(f'Группа {spec.group!r} используется в ГУ, пробах или настройках сетки.',
                                f'Group {spec.group!r} is used by boundary conditions, probes, or mesh settings.'))
        if operation not in ('subdivide', 'split_surface', 'remove_duplicate_surface_group') and not isinstance(spec, InclusionShape):
            orientations = grain_orientations(project, case, old_names)
        input_dir = project / 'inputs' / uuid.uuid4().hex
        rel_dir = input_dir.relative_to(project)
        with tempfile.TemporaryDirectory(prefix='.mesh-', dir=input_dir.parent) as temp:
            staging = Path(temp)
            mesh_file = staging / 'mesh.msh'
            result = _edit_mesh_file(source, mesh_file, operation, spec)
            info = describe_mesh(mesh_file)
            hidden = set(partitions)
            if isinstance(spec, SurfacePartition):
                hidden.add(spec.group)
            summary = {'nodes': info['nodes'], 'elements': info['elements'],
                       'boundary_groups': [group['name'] for group in info['groups']
                                           if group['dimension'] == 2 and group['name'] not in hidden]}
            if operation == 'cut':
                result['affected_references'] = _cut_reference_changes(case, info, reassign_references or {})
                if preview:
                    return {**result, **summary, 'applied': False, 'revision': revision}
                if reassign_references:
                    check_boundary_conditions(mesh_file, case.get('boundary_conditions', {}), info['groups'],
                                              case.get('time', {}), _case_dimension(case))
                result['applied'] = True
            if isinstance(spec, SurfacePartition):
                spec.names = [part['name'] for part in result['parts']]
                result.update(applied=not preview, revision=revision)
                if preview:
                    return {**result, **summary}
            if operation in ('split_surface', 'remove_duplicate_surface_group'):
                if (info['nodes'], info['elements'], info['types'], info['bounds']) != (
                    old_info['nodes'], old_info['elements'], old_info['types'], old_info['bounds']
                ):
                    raise ValueError(tr('Операция изменила геометрию сетки.', 'The operation changed the mesh geometry.'))
            _check_mesh_references(case, info)
            names = _volume_names(info)
            updates = result.pop('new_orientations', {})
            if operation == 'subdivide':
                if info['groups'] != old_info['groups']:
                    raise ValueError(tr('Подразделённая сетка потеряла физические группы.',
                                        'The subdivided mesh lost physical groups.'))
            elif operation == 'split_surface':
                if any(group not in info['groups'] for group in old_info['groups']):
                    raise ValueError(tr('Разбиение потеряло исходные физические группы.',
                                        'The partition lost existing physical groups.'))
            elif isinstance(spec, RemoveDuplicateSurface):
                expected = [group for group in old_info['groups']
                            if group['dimension'] != 2 or group['name'] != spec.group]
                if info['groups'] != expected:
                    raise ValueError(tr('Не удалось удалить только выбранную группу граней.',
                                        'Could not remove just the selected face group.'))
            elif isinstance(spec, InclusionShape):
                if inclusion_material is None:
                    raise ValueError(tr('Укажите материал включения.', 'Specify the inclusion material.'))
                _assign_inclusion(case, [name for name in names if name != spec.group], spec.group, inclusion_material)
            elif updates or set(old_names) != set(names):
                implicit_material = len(case['materials']) == 1 and all(
                    'groups' not in material and 'file' not in (material.get('orientation') or {})
                    for material in case['materials'].values()
                )
                if updates or not implicit_material:
                    missing = (set(old_names) & set(names)) - orientations.keys()
                    if missing:
                        raise ValueError(tr('Не удалось прочитать ориентации всех сохранённых зёрен.',
                                            'Could not read the orientations of all retained grains.'))
                    angles = {**updates, **orientations} if operation == 'repartition' else {**orientations, **updates}
                    _write_grain_material(case, angles, names, staging, rel_dir / 'orientations.csv',
                                          include_region_field=operation != 'repartition')
                    result['orientation_csv'] = str(input_dir / 'orientations.csv')
            recipe.setdefault('mesh_edits', []).append({
                'operation': operation, 'parameters': spec.model_dump(mode='json', exclude_none=True)
            })
            if recipe.get('operation') == 'import_cad_mesh':
                cad_source = within_project(project, str(source.parent.relative_to(project) / recipe['source']))
                shutil.copyfile(cad_source, staging / cad_source.name)
            if source.with_name('geometry.brep').is_file():
                shutil.copyfile(source.with_name('geometry.brep'), staging / 'geometry.brep')
            write_json(staging / 'mesh_recipe.json', recipe)
            case['mesh']['path'] = str(rel_dir / 'mesh.msh')
            staging.rename(input_dir)
        state['mesh'] = case['mesh']['path']
        try:
            action = {'subdivide': 'subdivide_mesh', 'add': 'add_mesh_grains', 'repartition': 'repartition_mesh_grains',
                      'cut': 'cut_mesh_sine', 'inclusion': 'create_crystal_inclusion',
                      'split_surface': 'split_surface', 'remove_duplicate_surface_group': operation}[operation]
            store_state(project, state, action=action)
        except Exception:
            shutil.rmtree(input_dir)
            raise
        return {**result, **summary, 'mesh_path': str(input_dir / 'mesh.msh'),
                'revision': state['revision']}



def _sync_grain_configurations(project: Path, state: dict, previous: dict, action: str) -> None:
    ensemble = state.get('grain_configurations')
    if not ensemble:
        return
    if state['mesh'] != previous['mesh']:
        if action in SURFACE_ACTIONS:
            ensemble['surface_mesh'] = state['mesh']
        elif action not in GRAIN_LAYOUT_ACTIONS and action != 'align_periodic_rve':
            # A new topology starts a new ensemble. The prior one remains in Undo.
            del state['grain_configurations']
            return
    for item in ensemble['items']:
        if item['id'] == ensemble['active']:
            if action in GRAIN_LAYOUT_ACTIONS:
                item.pop('microstructure', None)
                item['seed'] = None
                item['grain_count'] = len(_volume_names(mesh_data(project, state)))
            item.update(mesh=state['mesh'], materials=state['case']['materials'],
                        surface_mesh=ensemble['surface_mesh'])
            break


def _configuration_info(item: dict) -> dict:
    return {key: item[key] for key in ('id', 'name', 'grain_count', 'seed', 'microstructure') if key in item}


def grain_configurations(state: dict) -> dict:
    ensemble = state.get('grain_configurations') or {}
    return {'active': ensemble.get('active'), 'items': [_configuration_info(item) for item in ensemble.get('items', [])]}


def _configuration_ensemble(state: dict) -> dict:
    if not state['mesh'] or not state['case']:
        raise ValueError(tr('Сначала добавьте объёмную сетку Hex8.', 'Add a 3D Hex8 mesh first.'))
    return state.setdefault('grain_configurations', {'surface_mesh': state['mesh'], 'active': None, 'items': []})


def _configuration_name(name: str) -> str:
    name = name.strip()
    if not name or len(name) > 80 or not name.isprintable():
        raise ValueError(tr('Укажите название длиной от 1 до 80 символов.', 'Enter a name of 1 to 80 characters.'))
    return name


def _append_configuration(ensemble: dict, name: str, state: dict, count: int, seed: int | None) -> dict:
    existing = {item['name'] for item in ensemble['items']}
    if name in existing:
        raise ValueError(tr(f'Конфигурация «{name}» уже существует.', f'Configuration "{name}" already exists.'))
    item = {'id': uuid.uuid4().hex, 'name': name, 'seed': seed, 'grain_count': count,
            'mesh': state['mesh'], 'materials': state['case']['materials'], 'surface_mesh': ensemble['surface_mesh']}
    ensemble['items'].append(item)
    return item


def _configuration_state(project: Path, revision: int) -> dict:
    state = project_state(project)
    if state['revision'] != revision:
        raise ValueError(tr('Постановка уже изменилась. Обновите список конфигураций.',
                            'The case has changed. Refresh its configurations.'))
    return state


def save_grain_configuration(project: Path, revision: int, name: str) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        ensemble = _configuration_ensemble(state)
        info = mesh_data(project, state)
        if info['dimension'] != 3 or info['types'] != {'Hexahedron 8': info['elements']}:
            raise ValueError(tr('Для конфигураций нужна объёмная сетка Hex8.',
                                'Grain configurations require a 3D Hex8 mesh.'))
        item = _append_configuration(ensemble, _configuration_name(name), state, len(_volume_names(info)), None)
        ensemble['active'] = item['id']
        store_state(project, state, action='grain_configuration_save')
        return {**grain_configurations(state), 'revision': state['revision']}


def _configuration_input(project: Path, source: Path, partition, *, created: list[Path]) -> tuple[str, dict]:
    target = project / 'inputs' / uuid.uuid4().hex
    with tempfile.TemporaryDirectory(prefix='.configuration-', dir=target.parent) as temp:
        staging = Path(temp)
        result = partition(staging, target.relative_to(project))
        # CAD source and replay history remain available on every view of the shared mesh.
        recipe = _saved_mesh_recipe(source)
        if recipe:
            write_json(staging / 'mesh_recipe.json', recipe)
        for name in (recipe.get('source'), 'geometry.brep'):
            if name and Path(name).name == name and source.with_name(name).is_file():
                shutil.copyfile(source.with_name(name), staging / name)
        staging.rename(target)
        created.append(target)
    return str((target / 'mesh.msh').relative_to(project)), result


def generate_grain_configurations(project: Path, revision: int, count: int, grain_count: int | None, seed: int,
                                  prefix: str, randomize_orientations: bool = False, distribution: dict | None = None) -> dict:
    if type(count) is not int or not 1 <= count <= MAX_CONFIGURATION_BATCH:
        raise ValueError(tr('Укажите от 1 до 32 конфигураций за раз.', 'Generate 1 to 32 configurations at a time.'))
    prefix = _configuration_name(prefix)
    if (grain_count is None) == (distribution is None):
        raise ValueError(tr('Задайте число зёрен или расширенное распределение.',
                            'Specify a grain count or an advanced size distribution.'))
    if distribution is None:
        spec = MeshGrains.model_validate({'count': grain_count, 'seed': seed})
    else:
        spec = ConfiguredMeshGrains.model_validate({'distribution': distribution, 'seed': seed})
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        ensemble = _configuration_ensemble(state)
        info = mesh_data(project, state)
        names = _volume_names(info)
        source = within_project(project, state['mesh'])
        case = state['case']
        source_angles = grain_orientations(project, case, names)
        if not randomize_orientations and (not names or any(name not in source_angles for name in names)):
            raise ValueError(tr('Для сохранения ориентаций задайте их для всех исходных зёрен.',
                                'Set orientations for all source grains to retain them.'))
        if ensemble['active'] is None:
            baseline = tr('Исходная', 'Baseline')
            used = {item['name'] for item in ensemble['items']}
            while baseline in used:
                baseline += ' +'
            ensemble['active'] = _append_configuration(ensemble, baseline, state, len(names), None)['id']
        created = []
        try:
            for index in range(count):
                seeded = spec.model_copy(update={'seed': spec.seed + index})
                name = _configuration_name(f'{prefix} {seeded.seed}')

                def partition(staging: Path, relative: Path) -> dict:
                    result = edit_hex_mesh(source, staging / 'mesh.msh', 'repartition', seeded)
                    orientations = result['new_orientations']
                    if not randomize_orientations:
                        # Keep the orientation set by grain order, repeating it when adding grains.
                        orientations = dict(zip(orientations, cycle(source_angles[group] for group in sorted(names))))
                    candidate = {**case, 'materials': case['materials']}
                    _write_grain_material(candidate, orientations, list(orientations), staging,
                                          relative / 'orientations.csv', include_region_field=False)
                    return {'materials': candidate['materials'], 'grain_count': len(result['grains']),
                            'microstructure': result.get('microstructure')}

                mesh, layout = _configuration_input(project, source, partition, created=created)
                candidate = {**state, 'mesh': mesh, 'case': {**case, 'materials': layout['materials']}}
                _check_mesh_references(case, mesh_data(project, candidate))
                item = _append_configuration(ensemble, name, candidate, layout['grain_count'], seeded.seed)
                if layout['microstructure'] is not None:
                    item['microstructure'] = layout['microstructure']
            store_state(project, state, action='grain_configuration_generate')
        except Exception:
            for directory in created:
                shutil.rmtree(directory)
            raise
        return {**grain_configurations(state), 'revision': state['revision']}


def _find_configuration(ensemble: dict, configuration_id: str) -> dict:
    for item in ensemble['items']:
        if item['id'] == configuration_id:
            return item
    raise ValueError(tr('Конфигурация не найдена на текущей сетке.', 'Configuration was not found on the current mesh.'))


def _apply_configuration(project: Path, state: dict, item: dict, created: list[Path]) -> dict:
    ensemble = state['grain_configurations']
    mesh = item['mesh']
    if item['surface_mesh'] != ensemble['surface_mesh']:
        source = within_project(project, ensemble['surface_mesh'])
        layout = within_project(project, mesh)

        def partition(staging: Path, relative: Path) -> dict:
            apply_grain_layout(source, layout, staging / 'mesh.msh')
            return {}

        mesh, _ = _configuration_input(project, source, partition, created=created)
    case = {**state['case'], 'mesh': {**state['case']['mesh'], 'path': mesh}, 'materials': deepcopy(item['materials'])}
    candidate = {**state, 'mesh': mesh, 'case': case}
    _check_mesh_references(case, mesh_data(project, candidate))
    return candidate


def select_grain_configuration(project: Path, revision: int, configuration_id: str) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        ensemble = _configuration_ensemble(state)
        item = _find_configuration(ensemble, configuration_id)
        if ensemble['active'] == configuration_id:
            return {**grain_configurations(state), 'revision': revision}
        created = []
        try:
            candidate = _apply_configuration(project, state, item, created)
            ensemble['active'] = configuration_id
            item.update(mesh=candidate['mesh'], surface_mesh=ensemble['surface_mesh'])
            store_state(project, candidate, action='grain_configuration_select')
        except Exception:
            for directory in created:
                shutil.rmtree(directory)
            raise
        return {**grain_configurations(candidate), 'revision': candidate['revision']}


def remove_grain_configuration(project: Path, revision: int, configuration_id: str) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        ensemble = _configuration_ensemble(state)
        ensemble['items'].remove(_find_configuration(ensemble, configuration_id))
        if ensemble['active'] == configuration_id:
            ensemble['active'] = None
        store_state(project, state, action='grain_configuration_remove')
        return {**grain_configurations(state), 'revision': state['revision']}


def rename_surface_groups(project: Path, names: dict[str, str], revision: int, *, preview: bool = False) -> dict:
    names = {group: name.strip() for group, name in names.items()}
    if any(not name or len(name) > 96 or not name.isprintable() or '"' in name or '\\' in name for name in names.values()):
        raise ValueError(tr('Введите имя грани до 96 символов без кавычек, обратной косой черты и управляющих символов.',
                            'Enter a face name of up to 96 characters, without quotes, backslashes, or control characters.'))
    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Выберите грань снова.',
                                'The case has changed. Select the face again.'))
        groups = mesh_data(project, state)['groups']
        tags = {}
        for group, name in names.items():
            matches = [item for item in groups if item['dimension'] == 2 and item['name'] == group]
            if len(matches) != 1:
                raise ValueError(tr(f'Группа граней «{group}» не найдена или её имя неоднозначно.',
                                    f'Face group "{group}" was not found or its name is ambiguous.'))
            if name != group:
                tags[int(matches[0]['id'].split(':')[1])] = name
        renames = {group: name for group, name in names.items() if name != group}
        occupied = {item['name'] for item in groups if item['dimension'] != 2 or item['name'] not in renames}
        if occupied.intersection(renames.values()) or len(set(renames.values())) != len(renames):
            raise ValueError(tr('Имена групп после переименования должны быть уникальны.',
                                'Group names must be unique after renaming.'))
        result = {'renamed': renames, 'revision': revision, 'applied': False}
        if preview or not renames:
            return result

        previous = within_project(project, state['mesh'])
        recipe = current_cad_recipe(project, state)
        editable = recipe if recipe is not None else _saved_mesh_recipe(previous)
        cuts = {step['parameters']['group']: step['parameters'] for step in editable.get('mesh_edits', [])
                if step['operation'] == 'cut'}
        partitions = [step['parameters'] for step in editable.get('mesh_edits', [])
                      if step['operation'] == 'split_surface']
        children = {name for parameters in partitions for name in parameters['names']}
        input_dir = project / 'inputs' / uuid.uuid4().hex
        with tempfile.TemporaryDirectory(prefix='.mesh-', dir=input_dir.parent) as temp:
            staging = Path(temp)
            write_surface_names(previous, staging / previous.name, tags)
            for filename in ('geometry.brep', 'orientations.csv'):
                attachment = previous.with_name(filename)
                if attachment.is_file():
                    shutil.copyfile(attachment, staging / filename)
            for group, parameters in cuts.items():
                parameters['group'] = renames.get(group, group)
            for parameters in partitions:
                group = parameters['group']
                parameters['group'] = renames.get(group, group)
                parameters['names'] = [renames.get(name, name) for name in parameters['names']]
            if recipe is not None:
                aliases = recipe.setdefault('boundary_names', {})
                originals = {name: original for original, name in aliases.items()}
                for group, name in renames.items():
                    if group not in cuts and group not in children:
                        original = originals.get(group, group)
                        if name == original:
                            aliases.pop(original, None)
                        else:
                            aliases[original] = name
                for rule in recipe.get('refinements', []):
                    rule['groups'] = [renames.get(group, group) for group in rule['groups']]
                source = _cad_source(project, previous, recipe)
                if source is not None:
                    recipe['source'] = 'source' + source.suffix.lower()
                    shutil.copyfile(source, staging / recipe['source'])
            if editable:
                write_json(staging / 'mesh_recipe.json', editable)
            mesh_path = str((input_dir / previous.name).relative_to(project))
            case = state['case']
            if case is not None:
                case['mesh']['path'] = mesh_path
                for condition in case.get('boundary_conditions', {}).get('boundary', []):
                    if condition.get('group') in renames:
                        condition['group'] = renames[condition['group']]
                for probe in case.get('probes', {}).get('fields', []):
                    if probe.get('node_set') in renames:
                        probe['node_set'] = renames[probe['node_set']]
            staging.rename(input_dir)
            state['mesh'] = mesh_path
            try:
                store_state(project, state, action='rename_surface_groups')
            except Exception:
                shutil.rmtree(input_dir)
                raise
        return {**result, 'revision': state['revision'], 'applied': True, 'mesh_path': str(project / mesh_path)}


def rename_surface_group(project: Path, group: str, name: str, revision: int) -> dict:
    return rename_surface_groups(project, {group: name}, revision)


def restore_cad_surface_names(project: Path, revision: int, previous_mesh: str | None = None, *, preview: bool = True) -> dict:
    with PROJECT_LOCK:
        state = project_state(project)
        if state['revision'] != revision:
            raise ValueError(tr('Постановка уже изменилась. Сначала вызовите inspect_case.',
                                'The case has changed. Call inspect_case first.'))
        recipe = current_cad_recipe(project, state)
        if recipe is None:
            raise ValueError(tr('Для восстановления имён нужен сохранённый CAD-исходник активной сетки.',
                                'Restoring surface names requires the saved CAD source of the active mesh.'))
        active = within_project(project, state['mesh'])
        source = _cad_source(project, active, recipe)
        candidates = ([within_project(project, previous_mesh)] if previous_mesh else
                      sorted((project / 'inputs').glob('*/mesh.msh'), key=lambda path: path.stat().st_mtime_ns, reverse=True))
        for candidate in candidates:
            if candidate == active or not candidate.is_file():
                continue
            previous = current_cad_recipe(project, {'mesh': str(candidate)})
            if previous is None or not previous_mesh and not (previous.get('groups') or previous.get('boundary_names')):
                continue
            earlier_source = _cad_source(project, candidate, previous)
            if source is not None:
                same_solid = (earlier_source is not None and earlier_source.is_file() and
                              source.suffix == earlier_source.suffix and cmp(source, earlier_source, shallow=False))
            else:
                same_solid = earlier_source is None and recipe['steps'] == previous['steps']
            if same_solid:
                break
        else:
            raise ValueError(tr('В проекте не найдена прежняя сетка с именами граней того же CAD-исходника.',
                                'No previous mesh with surface names for the same CAD source was found in the project.'))

        model = CadMeshOptions if source is not None else CadRecipe
        options = [model.model_validate({key: value for key, value in data.items() if key in model.model_fields})
                   for data in (recipe, previous)]
        current_groups, previous_groups = cad_surface_memberships(*options, source)
        by_membership = {members: name for name, members in previous_groups.items()}
        if (len(by_membership) != len(previous_groups) or len(set(current_groups.values())) != len(current_groups)
                or set(by_membership) != set(current_groups.values())):
            raise ValueError(tr('Прежние и текущие группы CAD не соответствуют один к одному. Укажите нужные пары имён вручную.',
                                'Old and current CAD groups do not match one-to-one. Specify the name pairs manually.'))
        names = {name: by_membership[members] for name, members in current_groups.items() if name != by_membership[members]}
        result = rename_surface_groups(project, names, revision, preview=preview)
        return {**result, 'previous_mesh': str(candidate.relative_to(project))}


def save_case(project: Path, case: dict, revision: int, *, split_orientation_tables: bool = False,
              action: str = 'save_case') -> None:
    if not isinstance(case, dict) or not isinstance(case.get('mesh'), dict):
        raise ValueError(tr('В JSON требуется объект mesh.', 'The JSON must contain a mesh object.'))
    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Обновите её перед применением правок.', 'The case has changed. Refresh it before applying your changes.'))
        if case['mesh'].get('path') != state['mesh'] or state['mesh'] is None:
            raise ValueError(tr('Меняйте файл сетки через импорт или генерацию.', 'To change the mesh file, import or generate a new mesh.'))
        candidate = {**state, 'case': case}
        directory = _split_shared_orientation_tables(project, case, mesh_data(project, state)) if split_orientation_tables else None
        try:
            validation = validate_case(project, candidate)
            if not validation['valid']:
                raise ValueError(' '.join(validation['issues']))
            store_state(project, candidate, action=action)
        except Exception:
            if directory is not None:
                shutil.rmtree(directory)
            raise


def _crystal_groups(project: Path, state: dict) -> dict:
    groups = _volume_names(mesh_data(project, state))
    materials = state['case']['materials']
    return {grain: owner for grain, owner in sorted(_material_owners(materials, groups).items())
            if materials[owner]['type'] == 'crystal_plasticity'}


def inspect_grain_texture(project: Path) -> dict:
    state = project_state(project)
    groups = _crystal_groups(project, state)
    orientations = grain_orientations(project, state['case'], list(groups))
    return {'revision': state['revision'], 'degrees': {
        group: list(map(math.degrees, orientations[group])) if group in orientations else None for group in groups}}


def set_grain_texture(project: Path, revision: int, seed=None, degrees=None) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision)
        owners = _crystal_groups(project, state)
        if not owners or (seed is None) == (degrees is None):
            raise ValueError(tr('Для зёрен модели пластичности кристаллов задайте либо seed, либо таблицу углов.',
                                'For crystal-plasticity grains provide either a seed or a table of angles.'))
        if seed is not None:
            if type(seed) is not int or not 0 <= seed <= 2**32-1:
                raise ValueError(tr('Seed должен быть целым от 0 до 4294967295.', 'Seed must be an integer from 0 to 4294967295.'))
            rng = random.Random(seed)
            angles = {group: [math.tau*rng.random(), math.acos(rng.uniform(-1, 1)), math.tau*rng.random()]
                      for group in owners}
        else:
            if not isinstance(degrees, dict) or set(degrees) != set(owners) or any(
                    _bunge_angles(row) is None for row in degrees.values()):
                raise ValueError(tr('Для каждого физического зерна нужны три конечных угла Бунге в градусах.',
                                    'Each physical grain requires three finite Bunge angles in degrees.'))
            previous = grain_orientations(project, state['case'], list(owners))
            angles = {}
            for group, row in degrees.items():
                current = previous.get(group)
                angles[group] = (list(current) if current and list(map(math.degrees, current)) == list(row)
                                 else list(map(math.radians, row)))
        tables = defaultdict(dict)
        for group, owner in owners.items():
            tables[owner][group] = angles[group]
        directory = project / 'inputs' / uuid.uuid4().hex
        try:
            for index, (owner, table) in enumerate(tables.items()):
                if len(table) == 1:
                    orientation = {'type': 'euler_bunge', 'angles': next(iter(table.values()))}
                else:
                    directory.mkdir(exist_ok=True)
                    path = directory / f'orientations-{index}.csv'
                    with path.open('w', encoding='utf-8', newline='') as stream:
                        stream.write(BUNGE_HEADER + '\n')
                        csv.writer(stream).writerows((group, *row) for group, row in table.items())
                    orientation = {'type': 'euler_bunge', 'file': str(path.relative_to(project))}
                state['case']['materials'][owner]['orientation'] = orientation
            save_case(project, state['case'], revision, action='set_grain_texture')
        except Exception:
            if directory.exists():
                shutil.rmtree(directory)
            raise
        return {'revision': revision + 1, 'seed': seed, 'degrees': {
            group: list(map(math.degrees, row)) for group, row in angles.items()}}


def periodic_mesh(project: Path, tolerance=None, *, align=False, revision=None) -> dict:
    with PROJECT_LOCK:
        state = _configuration_state(project, revision) if align else project_state(project)
        if not state['mesh']:
            raise ValueError(tr('Сначала добавьте объёмную сетку.', 'Add a volume mesh first.'))
        source = within_project(project, state['mesh'])
        if tolerance is None:
            tolerance = next((row.get('tolerance') for row in state['case']['boundary_conditions']['boundary']
                              if row['kind'] == 'periodic'), None)
        report, updates = audit_rve(source, tolerance)
        crystal = set(_crystal_groups(project, state)).intersection(report['grains'])
        uniform = grain_orientations(project, state['case'], sorted(crystal))
        nonuniform = sorted(crystal.difference(uniform))
        if not align or not updates:
            return {**report, 'nonuniform_grains': nonuniform, 'revision': state['revision']}
        directory = project / 'inputs' / uuid.uuid4().hex
        directory.mkdir()
        aligned = directory / 'mesh.msh'
        try:
            minimum = write_aligned(source, aligned, updates)
            verified, remaining = audit_rve(aligned, report['tolerance'])
            if remaining:
                raise ValueError(tr('После выравнивания остались несовпадающие узлы.',
                                    'Nodes still differ after alignment.'))
            for attachment in source.parent.iterdir():
                if attachment.is_file() and attachment != source:
                    shutil.copy2(attachment, directory / attachment.name)
            state['mesh'] = state['case']['mesh']['path'] = str(aligned.relative_to(project))
            validation = validate_case(project, state)
            if not validation['valid']:
                raise ValueError(' '.join(validation['issues']))
            store_state(project, state, action='align_periodic_rve')
        except Exception:
            shutil.rmtree(directory)
            raise
        return {**verified, 'nonuniform_grains': nonuniform, 'revision': state['revision'], 'aligned_nodes': len(updates),
                'previous_max_gap': report['max_gap'], 'minimum_jacobian': minimum}


def set_material_orientation(project: Path, revision: int, material: str, orientation: dict) -> dict:
    result = set_material_orientations(project, revision, {material: orientation}, action='set_material_orientation')
    return {'revision': result['revision'], 'material': material, 'orientation': orientation}


def set_material_orientations(project: Path, revision: int, orientations: dict, *,
                              action: str = 'set_material_orientations') -> dict:
    """Replace orientations in one validated revision, retaining the current mesh."""
    if not orientations:
        raise ValueError(tr('Укажите ориентацию хотя бы одного материала.', 'Provide at least one material orientation.'))
    with PROJECT_LOCK:
        state = project_state(project)
        if state['revision'] != revision:
            raise ValueError(tr('Постановка уже изменилась. Сначала вызовите inspect_case.',
                                'The case has changed. Call inspect_case first.'))
        case = state['case']
        materials = case.get('materials', {}) if case else {}
        for material, orientation in orientations.items():
            if material not in materials:
                raise ValueError(tr(f'Материал «{material}» отсутствует в постановке.',
                                    f'Material "{material}" is absent from the case.'))
            entry = materials[material]
            for key in entry.keys() & ORIENTATION_KEYS:
                del entry[key]
            entry['orientation'] = orientation
        save_case(project, case, revision, action=action)
        return {'revision': revision + 1, 'orientations': orientations}


def set_material_rotations(project: Path, revision: int, axis: str, angles_deg: dict) -> dict:
    """Set named materials' starting orientations about one laboratory axis."""
    if axis not in ('x', 'y', 'z') or not isinstance(angles_deg, dict) or not angles_deg or not all(
            _finite_number(angle) for angle in angles_deg.values()):
        raise ValueError(tr('Укажите ось x/y/z и конечные углы в градусах.',
                            'Specify an x/y/z axis and finite angles in degrees.'))
    orientations = {name: {'type': 'euler_bunge', 'angles': axis_rotation_bunge(axis, math.radians(angle))}
                    for name, angle in angles_deg.items()}
    result = set_material_orientations(project, revision, orientations, action='set_material_rotations')
    return {**result, 'axis': axis, 'angles_deg': angles_deg}


def set_grain_parameters(project: Path, revision: int, group: str, elastic_scale: float | None = None,
                         params: dict | None = None) -> dict:
    if elastic_scale is None and not params:
        raise ValueError(tr('Укажите множитель упругих констант или параметры зерна.',
                            'Provide an elastic scale or grain parameters.'))
    if elastic_scale is not None and (not math.isfinite(elastic_scale) or elastic_scale <= 0):
        raise ValueError(tr('Множитель упругих констант должен быть конечным и положительным.',
                            'The elastic scale must be finite and positive.'))
    if params and params.keys() - CrystalParameters.model_fields.keys():
        raise ValueError(tr('Передайте только числовые параметры модели кристаллопластичности.',
                            'Pass only numeric crystal-plasticity parameters.'))

    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Сначала вызовите inspect_case.',
                                'The case has changed. Call inspect_case first.'))
        if not state['case'] or not state['mesh']:
            raise ValueError(tr('Сначала добавьте сетку.', 'Add a mesh first.'))
        case = state['case']
        dimension = _case_dimension(case)
        groups = [g['name'] for g in mesh_data(project, state)['groups'] if g['dimension'] == dimension]
        if group not in groups:
            raise ValueError(tr(f'В сетке нет объёмной группы «{group}».',
                                f'The mesh has no volume group "{group}".'))
        materials = case['materials']
        owners = _material_owners(materials, groups)
        source_name = owners[group]
        source = materials[source_name]
        if source.get('type') != 'crystal_plasticity':
            raise ValueError(tr('Для зерна требуется модель кристаллопластичности.',
                                'The grain must use a crystal-plasticity model.'))
        original_params = source['params']
        updated = dict(original_params)
        if elastic_scale is not None:
            for key in ('c11', 'c12', 'c44'):
                updated[key] *= elastic_scale
        updated.update(params or {})
        CrystalParameters.model_validate({key: updated[key] for key in CrystalParameters.model_fields if key in updated})

        other_groups = [name for name, owner in owners.items() if owner == source_name and name != group]
        target = source_name
        if other_groups:
            target = f'{source_name}_{group}'
            if target in materials:
                target += '_' + uuid.uuid4().hex[:8]
            materials[source_name] = {**source, 'groups': other_groups}
            materials[target] = {**source, 'groups': [group]}
        materials[target]['params'] = updated
        save_case(project, case, revision, split_orientation_tables=True, action='set_grain_parameters')
        changed = {key: {'before': original_params[key], 'after': updated[key]}
                   for key in CrystalParameters.model_fields if original_params.get(key) != updated[key]}
        return {'revision': revision + 1, 'group': group, 'material': target, 'changed': changed,
                'orientation': materials[target].get('orientation')}


def orient_voxel_layers(project: Path, layer_axis: str, after_layer: int, rotation_axis: str,
                        angle_rad: float, revision: int) -> dict:
    if rotation_axis not in ('x', 'y', 'z') or type(angle_rad) not in (int, float) or not math.isfinite(angle_rad):
        raise ValueError(tr('Укажите ось поворота x/y/z и конечный угол в радианах.',
                            'Specify a rotation axis x/y/z and a finite angle in radians.'))
    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка уже изменилась. Обновите её перед применением правок.',
                                'The case has changed. Refresh it before applying your changes.'))
        case = state['case']
        materials = case.get('materials', {}) if case else {}
        if not state['mesh'] or len(materials) != 1 or next(iter(materials.values())).get('type') != 'crystal_plasticity':
            raise ValueError(tr('Нужна активная сетка с одним материалом кристаллопластичности.',
                                'An active mesh with one crystal plasticity material is required.'))
        material = {**next(iter(materials.values()))}
        material.pop('groups', None)
        angles = axis_rotation_bunge(rotation_axis, angle_rad)
        with tempfile.TemporaryDirectory(prefix='.mesh-', dir=project / 'inputs') as temporary:
            staging = Path(temporary)
            input_dir = project / 'inputs' / uuid.uuid4().hex
            result = split_voxel_layers(within_project(project, state['mesh']), staging / 'mesh.msh',
                                        layer_axis, after_layer)
            lower = result['lower_group']
            if (any(probe.get('node_set') == lower for probe in case.get('probes', {}).get('fields', []))
                    or any(bc.get('group') == lower for bc in case.get('boundary_conditions', {}).get('boundary', []))):
                raise ValueError(tr('Исходная объёмная группа используется в ГУ или пробах.',
                                    'The original volume group is used in boundary conditions or probes.'))
            mesh_path = str((input_dir / 'mesh.msh').relative_to(project))
            case['mesh']['path'] = mesh_path
            case['materials'] = {
                lower: material,
                result['upper_group']: {**material, 'orientation': {'type': 'euler_bunge', 'angles': angles}},
            }
            fields = case['output'].setdefault('fields', [])
            if 'region_id' not in fields:
                fields.append('region_id')
            staging.rename(input_dir)
        state['mesh'] = mesh_path
        try:
            store_state(project, state, action='orient_voxel_layers')
        except Exception:
            shutil.rmtree(input_dir)
            raise
        return {**result, 'angles_bunge_rad': angles, 'revision': state['revision']}


def upsert_boundary(project: Path, condition: dict, revision: int | None = None) -> None:
    with PROJECT_LOCK:
        state = project_state(project)
        case = state['case']
        if not case:
            raise ValueError(tr('Сначала загрузите сетку.', 'Load a mesh first.'))
        group = condition['group']
        dimension = _case_dimension(case)
        surfaces = {group['name'] for group in mesh_data(project, state)['groups'] if group['dimension'] == dimension - 1}
        if group not in surfaces:
            raise ValueError(tr(f'Группа граней {group!r} не найдена в сетке.', f'Face group {group!r} was not found in the mesh.'))
        axes = condition['fix']
        value = condition['value']
        if not isinstance(axes, list) or not axes or any(axis not in ('x', 'y', 'z') for axis in axes):
            raise ValueError(tr('Выберите хотя бы одну компоненту x, y или z.', 'Select at least one of the x, y, or z components.'))
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(tr('Задайте конечное числовое значение.', 'Enter a finite numeric value.'))
        boundary = case.setdefault('boundary_conditions', {}).setdefault('boundary', [])
        candidate = {'kind': 'dirichlet', 'group': group, 'fix': list(dict.fromkeys(axes)), 'value': value}
        amplitude = condition.get('amplitude')
        if amplitude:
            if amplitude not in case['boundary_conditions'].get('amplitudes', {}):
                raise ValueError(tr(f'Амплитуда {amplitude!r} не найдена.', f'Amplitude {amplitude!r} was not found.'))
            candidate['amplitude'] = amplitude
        boundary.append(candidate)
        save_case(project, case, state['revision'] if revision is None else revision, action='set_boundary')


def _expand_boundary_targets(project: Path, state: dict, conditions: list) -> list:
    """Expand a multi-face request into solver entries, checking pressure facet overlap."""
    expanded = []
    for condition in conditions:
        if not isinstance(condition, dict) or 'groups' not in condition:
            expanded.append(condition)
            continue
        targets = condition['groups']
        if ('group' in condition or not isinstance(targets, list) or not targets
                or any(not isinstance(name, str) or not name for name in targets)):
            raise ValueError(tr('Укажите либо одну грань, либо непустой список граней.',
                                'Specify a single face or a nonempty list of faces.'))
        names = dict.fromkeys(targets)
        if condition.get('kind') == 'pressure' and len(names) > 1:
            for surface in mesh_data(project, state)['surface']:
                overlap = names.keys() & set(surface['groups'])
                if len(overlap) > 1:
                    labels = ', '.join(sorted(overlap))
                    raise ValueError(tr(f'Группы {labels} содержат общие грани ячеек. Выберите неперекрывающиеся участки для одного давления.',
                                        f'Groups {labels} contain shared cell facets. Select nonoverlapping faces for one pressure condition.'))
        entry = {key: value for key, value in condition.items() if key != 'groups'}
        expanded.extend({**entry, 'group': name} for name in names)
    return expanded


def _append_boundary_batch(current: list, batch: list) -> list:
    accepted = append_boundary_entries(current, batch)[len(current):]
    if len(batch) <= 1 or len(accepted) == len(batch):
        return accepted
    if not accepted:
        for indices, _ in boundary_records(current):
            if len(indices) == len(batch):
                previous = [current[index] for index in indices]
                if append_boundary_entries(previous, batch) == previous:
                    return []
    raise ValueError(tr('Часть этого смещения уже задана отдельными ГУ. Выберите существующие ГУ для совместной замены.',
                        'Some of this displacement is already assigned separately. Select the existing conditions for a joint replacement.'))


def apply_boundary_conditions(project: Path, revision: int, conditions: list, amplitudes: dict, mode: str, *,
                              replace_ids: list[int] | None = None) -> dict:
    with PROJECT_LOCK:
        state = project_state(project)
        if revision != state['revision']:
            raise ValueError(tr('Постановка изменилась. Вызовите inspect_case перед правкой ГУ.',
                                'The case has changed. Inspect it again before editing boundary conditions.'))
        if not state['case']:
            raise ValueError(tr('Сначала загрузите сетку.', 'Load a mesh first.'))
        if mode not in ('append', 'replace') or not isinstance(conditions, list) or not isinstance(amplitudes, dict):
            raise ValueError(tr('Передайте режим, список ГУ и объект амплитуд.',
                                'Supply a mode, a list of conditions and an amplitude object.'))
        case = state['case']
        section = case.setdefault('boundary_conditions', {})
        existing = section.get('boundary', []) if mode == 'append' else []
        removed = set()
        if replace_ids is not None:
            records = {record['id']: indices for indices, record in boundary_records(existing)}
            if (mode != 'append' or not isinstance(replace_ids, list) or not replace_ids
                    or any(type(id_) is not int or id_ not in records for id_ in replace_ids)):
                raise ValueError(tr('Укажите существующие ГУ из текущей ревизии.',
                                    'Select existing conditions from the current revision.'))
            removed.update(index for id_ in replace_ids for index in records[id_])
        present_amplitudes = section.get('amplitudes', {})
        if mode == 'append':
            for name in set(present_amplitudes) & amplitudes.keys():
                if present_amplitudes[name] != amplitudes[name]:
                    raise ValueError(tr(f'Амплитуда {name!r} уже существует. Новая амплитуда требует другого имени.',
                                        f'Amplitude {name!r} already exists. Use a new name for a new amplitude.'))
        unchanged = [entry for index, entry in enumerate(existing) if index not in removed]
        additions = []
        for condition in conditions:
            batch = _expand_boundary_targets(project, state, [condition])
            accepted = _append_boundary_batch(unchanged + additions, batch) if mode == 'append' else batch
            if len(accepted) > 1:
                marker = uuid.uuid4().hex
                accepted = [{**entry, BOUNDARY_BATCH: marker} for entry in accepted]
            additions.extend(accepted)
        if replace_ids and len(set(replace_ids)) == 1 and len(removed) == len(additions) > 1:
            old_faces = {existing[index]['group'] for index in removed}
            new_faces = {entry['group'] for entry in additions
                         if isinstance(entry, dict) and isinstance(entry.get('group'), str)}
            if (len(old_faces) == len(additions) and old_faces == new_faces
                    and all(boundary_condition_law(entry) == boundary_condition_law(additions[0]) for entry in additions)):
                # Preserve the logical group even when a client sends one equal-law row per face.
                marker = existing[min(removed)][BOUNDARY_BATCH]
                additions = [{**entry, BOUNDARY_BATCH: marker} for entry in additions]
        insertion = min(removed, default=len(unchanged))
        section['boundary'] = unchanged[:insertion] + additions + unchanged[insertion:]
        section['amplitudes'] = {**present_amplitudes, **amplitudes}
        save_case(project, case, revision, action='apply_boundary_conditions')
        linked = {condition['amplitude'] for condition in section['boundary'] if condition.get('amplitude')}
        pending = list(linked)
        while pending:
            curve = section['amplitudes'][pending.pop()]
            if curve['type'] == 'sum':
                new_terms = set(curve['curves']) - linked
                linked.update(new_terms)
                pending.extend(new_terms)
        warnings = [tr(f'Кривая {name!r} сохранена отдельно. Чтобы она действовала, укажите её имя в поле amplitude нужного ГУ.',
                       f'Curve {name!r} was saved separately. Set amplitude inside the intended boundary condition to use it.')
                    for name in amplitudes if name not in linked]
        return {'revision': revision + 1, 'boundary_conditions': section,
                'boundary_groups': [record for _, record in boundary_records(section['boundary'])], 'warnings': warnings}


def _solver_diagnostic(project: Path, case: dict, mode: str, *args: str) -> list[str]:
    solver = command_path(str(fem_solver_path(load_settings())), 'fem_run')
    with ExitStack() as stack:
        spec = _case_file(stack, project, _solver_case(case))
        try:
            result = subprocess.run([solver, spec, mode, *args], cwd=project, capture_output=True,
                                    text=True, errors='replace', timeout=90)
        except subprocess.TimeoutExpired as error:
            raise ValueError(tr('Истекло время проверки FEM.', 'FEM diagnostic timed out.')) from error
    if result.returncode:
        if result.returncode == 2 and 'usage:' in result.stderr:
            raise ValueError(tr('Обновите fem_run для проверки устойчивости и подбора масс.',
                                'Update fem_run for stability checks and mass fitting.'))
        raise ValueError(result.stderr.strip().removeprefix('[fem_run] ERROR: ') or result.stdout[-500:])
    return result.stdout.splitlines()


def validate_case(project: Path, state: dict | None = None, *, preflight: bool = False) -> dict:
    state = state or project_state(project)
    if not state['case'] or not state['mesh']:
        return {'valid': False, 'issues': [tr('Добавьте сетку.', 'Add a mesh.')]}
    case = state['case']
    info = mesh_data(project, state)
    issues = []
    if not info['elements']:
        issues.append(tr('В сетке нет элементов для расчёта.', 'The mesh has no elements for analysis.'))
    if unsupported := info.get('unsupported_types'):
        names = ', '.join(unsupported)
        issues.append(tr(f'Решатель не поддерживает элементы {names}.', f'The solver does not support elements {names}.'))
    if 'minimum_cell_inradius' in info and info['minimum_cell_inradius'] <= 0:
        issues.append(tr('Найдены ячейки с нулевым или недопустимым вписанным радиусом.',
                         'The mesh contains cells with a zero or invalid inradius.'))
    materials = case.get('materials')
    if not isinstance(materials, dict) or not materials or not all(isinstance(item, dict) and 'type' in item for item in materials.values()):
        issues.append(tr('Укажите материалы и тип каждой модели.', 'Specify the materials and the type of each model.'))
        materials = {}
    dimension = _case_dimension(case)
    mesh = case['mesh']
    if mesh.get('problem_type') not in ('three_dimensional', 'plane_strain', 'plane_stress', 'axisymmetric'):
        issues.append(tr('Выберите тип задачи FEM.', 'Choose a FEM problem type.'))
    elif info['elements'] and info['dimension'] != dimension:
        issues.append(tr('Тип задачи и размерность сетки должны совпадать.', 'The problem type must match the mesh dimension.'))
    density = mesh.get('density')
    fit_mass = mesh.get('mass_from_dt', False)
    if type(fit_mass) is not bool or (fit_mass and 'node_mass' in mesh):
        issues.append(tr('Подбор масс по Δt несовместим с одинаковой массой всех узлов.',
                         'Mass fitting and uniform nodal mass are mutually exclusive.'))
    checks = case.get('stability', {})
    flags = {'enabled', 'courant', 'relaxation', 'hourglass', 'quasistatic', 'smooth_start'}
    values = {'hourglass_limit', 'rise_time', 'travel_length', 'external_wave_modulus'}
    if not isinstance(checks, dict) or set(checks) - flags - values:
        issues.append(tr('Неизвестный параметр проверки устойчивости.', 'Unknown stability option.'))
    else:
        for key in checks.keys() & flags:
            if type(checks[key]) is not bool:
                issues.append(tr(f'stability.{key} требует true или false.', f'stability.{key} requires a boolean.'))
        for key in checks.keys() & values:
            if not _finite_number(checks[key]) or checks[key] <= 0:
                issues.append(tr(f'stability.{key} должно быть конечным и положительным.',
                                 f'stability.{key} must be finite and positive.'))
    if ('density' in mesh or ('node_mass' not in mesh and not fit_mass)) and (not _finite_number(density) or density <= 0):
        issues.append(tr('Массовая плотность должна быть положительной.', 'Mass density must be positive.'))
    if 'node_mass' in mesh and (not _finite_number(mesh['node_mass']) or mesh['node_mass'] <= 0):
        issues.append(tr('Масса каждого узла должна быть положительной.', 'Mass per node must be positive.'))
    integration = mesh.get('default_integration')
    rule = integration.get('rule') if isinstance(integration, dict) else None
    if rule not in ('full', 'reduced'):
        issues.append(tr('Выберите полную или редуцированную интеграцию.', 'Choose full or reduced integration.'))
    elif rule == 'full' and SIMPLEX_NAMES.intersection(info['types']):
        issues.append(tr('Для Tet4 и Tri3 выберите одноточечное интегрирование (reduced).',
                         'Tet4 and Tri3 require one-point integration (reduced).'))
    else:
        hourglass = integration.get('hourglass', 0)
        if not _finite_number(hourglass) or hourglass < 0 or rule == 'full' and hourglass != 0:
            issues.append(tr('Коэффициент hourglass применяется только при редуцированной интеграции.',
                             'The hourglass coefficient applies only to reduced integration.'))
    if materials:
        issues.extend(_validate_material_parameters(materials))
        try:
            owners = _material_owners(materials, [g['name'] for g in info['groups'] if g['dimension'] == dimension])
            issues.extend(_validate_material_orientations(project, materials, owners))
        except ValueError as error:
            issues.append(str(error))
    time = case.get('time', {})
    for field in ('dt', 't_end'):
        value = time.get(field) if isinstance(time, dict) else None
        if not _finite_number(value) or value <= 0:
            issues.append(tr(f'Задайте положительное time.{field}.', f'Set time.{field} to a positive value.'))
    if isinstance(time, dict):
        coefficients = [time.get(key, 0) for key in ('damping', 'mass_damping')]
        if any(not _finite_number(v) or v < 0 for v in coefficients):
            issues.append(tr('Коэффициенты демпфирования должны быть конечными и неотрицательными.',
                             'Damping coefficients must be finite and non-negative.'))
        elif all(v > 0 for v in coefficients):
            issues.append(tr('Выберите одну схему демпфирования.', 'Choose one damping scheme.'))
    try:
        check_boundary_conditions(within_project(project, state['mesh']), case.get('boundary_conditions', {}),
                                  info['groups'], time, dimension)
        if not issues and any(row['kind'] == 'periodic' for row in case.get('boundary_conditions', {}).get('boundary', [])):
            _check_periodic_case(project, case, info['bounds'], dimension)
    except ValueError as error:
        issues.append(str(error))
    output = case.get('output')
    stem = output.get('stem') if isinstance(output, dict) else None
    if not isinstance(stem, str) or stem in ('', '.', '..') or any(char in stem for char in '/\\\x00'):
        issues.append(tr('Укажите имя выходной серии без разделителей пути в output.stem.',
                         'Set the output series name without path separators in output.stem.'))
    elif type(output.get('every_n_steps')) is not int or not 1 <= output['every_n_steps'] <= 2_147_483_647:
        issues.append(tr('Интервал записи кадров должен быть целым числом от 1 до 2 147 483 647.',
                         'The frame output interval must be a whole number from 1 to 2,147,483,647.'))
    if isinstance(output, dict) and 'fields' in output:
        fields = output['fields']
        supported = ('cauchy_stress', 'von_mises', 'mean_odqvist', 'region_id')
        if not isinstance(fields, list) or any(field not in supported for field in fields):
            issues.append(tr('Проверьте список полей в output.fields.', 'Check the list of fields in output.fields.'))
    if 'probes' in case:
        probes = case['probes']
        fields = probes.get('fields') if isinstance(probes, dict) else None
        if not isinstance(fields, list) or not fields:
            issues.append(tr('Добавьте хотя бы одну пробу CSV или отключите запись проб.',
                             'Add at least one CSV probe or turn off probe recording.'))
        else:
            stride = probes.get('every_n_steps')
            if type(stride) is not int or stride <= 0:
                issues.append(tr('Интервал записи проб должен быть положительным целым числом.',
                                 'The probe output interval must be a positive integer.'))
            node_groups = [group['name'] for group in info['groups'] if group['dimension'] in (dimension, dimension - 1)]
            for index, probe in enumerate(fields, 1):
                if (not isinstance(probe, dict) or probe.get('type') not in ('displacement', 'reaction')
                        or not isinstance(probe.get('name'), str) or probe.get('node_set') not in node_groups
                        or type(probe.get('component')) is not int or not 0 <= probe['component'] < dimension):
                    issues.append(tr(f'Проверьте тип, группу, компоненту и имя пробы {index}.',
                                     f'Check the type, group, component, and name of probe {index}.'))
    if preflight and not issues and 'stability' in case and checks.get('enabled', True):
        try:
            lines = _solver_diagnostic(project, case, '--check-stability')
            warnings = [line.removeprefix('[fem_run] ') for line in lines if 'STABILITY WARNING' in line]
            return {'valid': True, 'issues': [], 'warnings': warnings}
        except ValueError as error:
            issues.append(str(error))
    return {'valid': not issues, 'issues': issues}


def _check_periodic_case(project: Path, case: dict, bounds: list, dimension: int) -> None:
    """Use FEM's pairing, facet connectivity and Dirichlet overlap checks before saving."""
    solver = command_path(str(fem_solver_path(load_settings())), 'fem_run')
    def compile_boundaries(candidate):
        with ExitStack() as stack:
            spec = _case_file(stack, project, _solver_case(candidate))
            return subprocess.run([solver, spec, '--check-boundaries'], cwd=project, capture_output=True,
                                  text=True, errors='replace', timeout=60)

    try:
        result = compile_boundaries(case)
    except subprocess.TimeoutExpired as error:
        raise ValueError(tr('Истекло время проверки периодических ГУ.', 'Periodic boundary check timed out.')) from error
    if not result.returncode:
        return
    if result.returncode == 2 and 'usage:' in result.stderr:
        raise ValueError(tr('Для проверки периодичности требуется сборка fem_run с --check-boundaries.',
                            'Periodic validation requires a fem_run build with --check-boundaries.'))
    detail = result.stderr.strip().removeprefix('[fem_run] ERROR: ')
    if match := re.fullmatch(r'Periodic BC has no unique translated match on ([xyz]) for node (\d+)', detail):
        axis, node = match.groups()
        message = tr(f'При переносе по оси {axis.upper()} для узла с индексом {node} в решателе не найдена однозначная пара.',
                     detail + '.')
        # A separate, read-only trial can distinguish rounding noise from different facet connectivity.
        trial = deepcopy(case)
        periodic = next(row for row in trial['boundary_conditions']['boundary'] if row['kind'] == 'periodic')
        widths = [bounds[i + 3] - bounds[i] for i in range(dimension)]
        tolerance = 1e-5 * min(widths)
        if 'tolerance' not in periodic and tolerance > 1e-8 * max(widths):
            periodic['tolerance'] = tolerance
            try:
                compatible = compile_boundaries(trial).returncode == 0
            except subprocess.TimeoutExpired:
                compatible = False
            if compatible:
                message += tr(f' FEM подтвердил совпадение узлов и граней при допуске {tolerance:.6g}. Чтобы применить его, укажите этот допуск.',
                              f' FEM verified matching nodes and facets at tolerance {tolerance:.6g}. Enter this tolerance to apply it.')
        raise ValueError(message)
    raise ValueError(tr(f'Проверка периодического ГУ: {detail}', f'Periodic boundary check: {detail}'))


def validated_run_state(project: Path, state: dict | None = None) -> dict:
    if state is None:
        state = project_state(project)
    validation = validate_case(project, state)
    if not validation['valid']:
        raise ValueError(' '.join(validation['issues']))
    case = state['case']
    if case['mesh'].get('mass_from_dt') or ('stability' in case and case['stability'].get('enabled', True)):
        solver = command_path(str(fem_solver_path(load_settings())), 'fem_run')
        probe = subprocess.run([solver], capture_output=True, text=True, errors='replace', timeout=10)
        if '--check-stability' not in probe.stderr:
            raise ValueError(tr('Обновите fem_run для проверки устойчивости и подбора масс.',
                                'Update fem_run for stability checks and mass fitting.'))
    return state


def _solver_case(case: dict) -> dict:
    section = case.get('boundary_conditions', {})
    rows = section.get('boundary', [])
    if not any(BOUNDARY_BATCH in row for row in rows):
        return dict(case)
    return {**case, 'boundary_conditions': {**section, 'boundary': [
        {key: value for key, value in row.items() if key != BOUNDARY_BATCH} for row in rows
    ]}}


def estimate_run(project: Path) -> dict:
    with (project / 'runs' / '.solver.lock').open('ab') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(tr('В проекте уже идёт расчёт или замер времени.',
                                'A calculation or timing estimate is already running in this project.')) from error
        with PROJECT_LOCK:
            case = _solver_case(validated_run_state(project)['case'])
            solver = command_path(str(fem_solver_path(load_settings())), 'fem_run')
        with (tempfile.TemporaryDirectory(prefix='.estimate-', dir=project / 'runs') as output,
              tempfile.NamedTemporaryFile(mode='w', suffix='.json', prefix='.input-', dir=project, encoding='utf-8') as spec):
            case['output'].update(directory=output, stem='estimate')
            if 'probes' in case:
                case['probes']['csv'] = str(Path(output) / 'probes.csv')
            json.dump(case, spec, allow_nan=False)
            spec.flush()
            try:
                result = subprocess.run([solver, spec.name, '--estimate'], cwd=output, stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, encoding='utf-8', errors='replace',
                                        pass_fds=(lock.fileno(),), timeout=110)
            except subprocess.TimeoutExpired as error:
                raise ValueError(tr('Пробный расчёт превысил время ожидания.',
                                    'The timing run exceeded the time limit.')) from error
        if result.returncode == 2 and 'usage:' in result.stdout:
            raise ValueError(tr('Для оценки времени требуется обновлённый fem_run.',
                                'Timing estimates require an updated fem_run.'))
        if result.returncode:
            detail = result.stdout.strip().partition('[fem_run] ERROR: ')[2] or result.stdout.strip()
            raise ValueError(detail[-3000:] or tr('Пробный расчёт завершился с ошибкой.', 'The timing run failed.'))
        report = RUN_ESTIMATE.search(result.stdout)
        if report:
            sampled, total = int(report[1]), int(report[2])
            sample_seconds, seconds = float(report[3]), float(report[4])
            if sampled == min(2, total) and sampled > 0 and math.isfinite(seconds) and 0 < sample_seconds <= seconds:
                return {'sampled_steps': sampled, 'total_steps': total,
                        'sample_seconds': sample_seconds, 'estimated_seconds': seconds}
        raise ValueError(tr('Решатель не вернул корректный замер времени.', 'The solver did not return valid timing data.'))


def _find_start_request(project: Path, request_id: str) -> str | None:
    """Find a launch even if the solver adapter replied before Workbench saved metadata."""
    for run in (project / 'runs').iterdir():
        if not RUN_ID.fullmatch(run.name) or not run.resolve().is_relative_to(project) or not (run / 'run.log').is_file():
            continue
        meta = run / 'meta.json'
        try:
            if meta.is_file():
                saved = read_json(meta).get('request_id')
            else:
                saved = read_json(run / 'case.json').get(START_REQUEST_FIELD)
        except (OSError, ValueError, AttributeError):
            continue
        if saved == request_id:
            return run.name
    return None


def _run_case(state: dict, request_id: str | None, configuration: dict | None, batch_id: str | None = None) -> dict:
    case = _solver_case(state['case'])
    for field, value in ((START_REQUEST_FIELD, request_id), (RUN_CONFIGURATION_FIELD, configuration),
                         (RUN_BATCH_FIELD, batch_id)):
        case.pop(field, None)
        if value is not None:
            case[field] = value
    return case


def _case_file(stack: ExitStack, project: Path, case: dict) -> str:
    spec = stack.enter_context(tempfile.NamedTemporaryFile(
        mode='w', suffix='.json', prefix='.input-', dir=project, encoding='utf-8'))
    json.dump(case, spec, allow_nan=False)
    spec.flush()
    return spec.name


def _run_meta(state: dict, request_id: str | None) -> dict:
    binary = fem_solver_path(load_settings())
    return {'revision': state['revision'], 'solver': state['solver'],
            'binary': str(binary), 'binary_mtime_ns': binary.stat().st_mtime_ns, 'request_id': request_id}


def start_run(project: Path, request_id: str | None = None, *, chat_turn: str | None = None) -> dict:
    """Start a new operation or return the existing run for a replay of that operation."""
    if request_id is not None and (not isinstance(request_id, str) or not RUN_ID.fullmatch(request_id)):
        raise ValueError(tr('Некорректный идентификатор запроса на запуск.', 'Invalid run start request ID.'))
    project = project.resolve()
    runs = project / 'runs'
    runs.mkdir(exist_ok=True)
    with PROJECT_LOCK, (runs / '.start.lock').open('a') as lock, ExitStack() as stack:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if request_id is None and chat_turn is not None:
            request_id = uuid.uuid5(uuid.UUID(chat_turn), str(project_state(project)['revision'])).hex
        if request_id is not None and (existing := _find_start_request(project, request_id)):
            return run_status(project, existing)
        state = validated_run_state(project)
        ensemble = grain_configurations(state)
        configuration = next((item for item in ensemble['items'] if item['id'] == ensemble['active']), None)
        spec = _case_file(stack, project, _run_case(state, request_id, configuration))
        result = asyncio.run(solver_tool(project, 'fem_start', {'case_path': spec}))
        if configuration is not None:
            result['grain_configuration'] = configuration
        write_json(runs / result['run_id'] / 'meta.json', {
            **_run_meta(state, request_id),
            **({'grain_configuration': configuration} if configuration is not None else {}),
        })
    return result


def _batch_runs(project: Path, batch_id: str) -> dict:
    results = {}
    for path in (project / 'runs').iterdir():
        if not RUN_ID.fullmatch(path.name) or not path.resolve().is_relative_to(project) or not (path / 'run.log').is_file():
            continue
        try:
            case = read_json(path / 'case.json')
        except (OSError, ValueError):
            continue
        if isinstance(case, dict) and case.get(RUN_BATCH_FIELD) == batch_id:
            configuration = case.get(RUN_CONFIGURATION_FIELD)
            if isinstance(configuration, dict) and isinstance(configuration.get('id'), str):
                results[configuration['id']] = path.name
    return results


def start_grain_batch(project: Path, revision: int, configuration_ids: list[str], request_id: str | None = None,
                      *, chat_turn: str | None = None) -> dict:
    if (not isinstance(configuration_ids, list) or not 1 <= len(configuration_ids) <= MAX_CONFIGURATION_BATCH
            or any(not isinstance(item, str) or not RUN_ID.fullmatch(item) for item in configuration_ids)
            or len(set(configuration_ids)) != len(configuration_ids)):
        raise ValueError(tr('Выберите от 1 до 32 разных конфигураций.',
                            'Select 1 to 32 different configurations.'))
    if request_id is not None and (not isinstance(request_id, str) or not RUN_ID.fullmatch(request_id)):
        raise ValueError(tr('Некорректный идентификатор запроса на запуск.', 'Invalid run start request ID.'))
    if request_id is None:
        key = ':'.join([str(revision), *configuration_ids])
        request_id = uuid.uuid5(uuid.UUID(chat_turn), key).hex if chat_turn else uuid.uuid4().hex
    runs = project / 'runs'
    with PROJECT_LOCK, (runs / '.start.lock').open('a') as lock, ExitStack() as stack:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if existing := _batch_runs(project, request_id):
            if set(existing) != set(configuration_ids):
                raise ValueError(tr('Этот запрос уже использован для другой серии.',
                                    'This request was already used for a different batch.'))
            return {'batch_id': request_id, 'runs': [run_status(project, existing[id_]) for id_ in configuration_ids]}
        state = _configuration_state(project, revision)
        ensemble = _configuration_ensemble(state)
        items = [_find_configuration(ensemble, id_) for id_ in configuration_ids]
        created = []
        try:
            specs = []
            for item in items:
                candidate = validated_run_state(project, _apply_configuration(project, state, item, created))
                specs.append(_case_file(stack, project, _run_case(candidate, None, _configuration_info(item), request_id)))
            result = asyncio.run(solver_tool(project, 'fem_start_batch', {'case_paths': specs}))
        except Exception:
            # If a reply was lost, the detached batch still owns its archived case inputs.
            if not _batch_runs(project, request_id):
                for directory in created:
                    shutil.rmtree(directory)
            raise
        meta = _run_meta(state, None)
        for run, item in zip(result['runs'], items):
            details = {'grain_configuration': _configuration_info(item), 'batch_id': request_id}
            write_json(runs / run['run_id'] / 'meta.json', {**meta, **details})
            run.update(details)
        return {'batch_id': request_id, 'runs': result['runs']}


def run_directory(project: Path, run_id: str) -> Path:
    if not RUN_ID.fullmatch(run_id):
        raise ValueError(tr('Некорректный идентификатор прогона.', 'Invalid run ID.'))
    run = within_project(project, f'runs/{run_id}')
    if not (run / 'run.log').is_file():
        raise ValueError(tr('Прогон не найден.', 'Run not found.'))
    return run


def run_status(project: Path, run_id: str) -> dict:
    run = run_directory(project, run_id)
    log = run / 'run.log'
    details = {}
    meta = run / 'meta.json'
    if meta.is_file():
        saved = read_json(meta)
        details = {key: saved[key] for key in ('revision', 'grain_configuration', 'batch_id') if saved.get(key) is not None}
    elif (run / 'case.json').is_file():
        try:
            case = read_json(run / 'case.json')
        except (OSError, ValueError):
            case = {}
        if isinstance(case, dict):
            if configuration := case.get(RUN_CONFIGURATION_FIELD):
                details['grain_configuration'] = configuration
            if batch_id := case.get(RUN_BATCH_FIELD):
                details['batch_id'] = batch_id
    if (run / 'status.json').is_file():
        status = read_json(run / 'status.json')
        if status.get('state') == 'failed' and log.is_file():
            with log.open('rb') as stream:
                stream.seek(max(0, log.stat().st_size - 8192))
                tail = stream.read().decode('utf-8', errors='replace')
            stopped = re.search(r'STABILITY STOP [^\r\n]+', tail)
            if stopped:
                status['error'] = stopped.group()
                # Only expose a partial PVD when an accepted state was written.
                series = next(run.glob('*.pvd'), None)
                if series is not None and next(run.glob('*.vtu'), None):
                    status['pvd_path'] = str(series)
                    status['partial'] = True
        for artifact in ('pvd_path', 'csv_path'):
            if artifact in status:
                status[artifact] = str(run / Path(status[artifact]).name)
        return {'run_id': run_id, 'log_path': str(log), **status, **details}
    if details.get('batch_id') and (run / '.queued').is_file():
        with (run / '.running').open('rb') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                if (run / '.queued').is_file():
                    return {'run_id': run_id, 'log_path': str(log), 'state': 'queued', **details}
    return {**asyncio.run(solver_tool(project, 'fem_status', {'run_id': run_id})), **details}


def stop_run(project: Path, run_id: str) -> dict:
    status = run_status(project, run_id)
    if status['state'] != 'running':
        return status
    return asyncio.run(solver_tool(project, 'fem_stop', {'run_id': run_id}))


def _preview_source(directory: Path) -> tuple[str, float] | None:
    try:
        path = (directory / 'case.json').resolve()
        if not path.is_relative_to(directory):
            return None
        case = read_json(path)
        stem, dt = case['output']['stem'], case['time']['dt']
    except (OSError, ValueError, TypeError, KeyError):
        return None
    if isinstance(stem, str) and stem and _finite_number(dt) and dt > 0:
        return stem, dt
    return None


def list_runs(project: Path) -> list:
    runs = []
    for path in (project / 'runs').iterdir():
        log = path / 'run.log'
        if not RUN_ID.fullmatch(path.name) or not log.is_file():
            continue
        # Opening or exporting a scene changes the directory mtime.
        case = path / 'case.json'
        timestamp = (case if case.is_file() else log).stat().st_mtime
        runs.append((timestamp, path))
    runs.sort(reverse=True)
    statuses = []
    for timestamp, run in runs[:50]:
        status = {**run_status(project, run.name), 'modified_at': timestamp}
        if status['state'] == 'running' and (source := _preview_source(run)) is not None:
            latest = next(saved_frames(run, source[0], newest_first=True), None)
            if latest is not None:
                status['preview_step'] = latest[0]
        statuses.append(status)
    return statuses


def open_result(project: Path, run_id: str | None = None, preset: str = 'result',
                frame: int = -1, view: dict | None = None) -> dict:
    if preset not in ('result', 'shear') or type(frame) is not int or frame < -1:
        raise ValueError(tr('Укажите допустимый режим просмотра и номер кадра.',
                            'Choose a supported view preset and frame index.'))
    if run_id is None:
        run = next((item for item in list_runs(project) if item['state'] == 'succeeded'), None)
        if run is None:
            raise ValueError(tr('В проекте нет завершённого прогона.', 'The project has no successful run.'))
        run_id = run['run_id']
    status = run_status(project, run_id)
    directory = run_directory(project, run_id)
    pvd = Path(status.get('pvd_path', '')).resolve()
    if (status['state'] != 'succeeded' and not status.get('partial')) or not pvd.is_relative_to(directory) or not pvd.is_file():
        raise ValueError(tr('Завершённая PVD-серия недоступна.', 'The completed PVD series is unavailable.'))
    paraview = command_path(load_settings()['paraview'], 'ParaView')
    return open_view(project, directory, pvd, paraview, preset, frame, view or {})


def preview_result(project: Path, run_id: str) -> dict:
    directory = run_directory(project, run_id)
    source = _preview_source(directory)
    if source is None:
        raise ValueError(tr('Не удалось прочитать шаг времени и имя кадров прогона.',
                            'Could not read the run time step and frame name.'))
    stem, dt = source
    saved = list(saved_frames(directory, stem))
    if not saved:
        raise ValueError(tr('Расчёт ещё не записал ни одного полного кадра.',
                            'The run has not saved a complete frame yet.'))
    valid = []
    first_bad_step = None
    for step, path in saved:
        if has_finite_geometry(path):
            valid.append((step, path))
        elif first_bad_step is None:
            first_bad_step = step
    if not valid:
        raise ValueError(tr(f'Невозможно открыть сетку. Ни в одном сохранённом кадре нет полного набора конечных координат. Первый проблемный шаг {first_bad_step}.',
                            f'The mesh cannot be opened. No saved frame has a complete set of finite coordinates. First affected step {first_bad_step}.'))
    paraview = command_path(load_settings()['paraview'], 'ParaView')
    result = open_preview(directory, [(step * dt, path) for step, path in valid], paraview)
    return {**result, 'displayed_step': valid[-1][0], 'first_bad_step': first_bad_step}


def paraview_command(project: Path, action: str, run_id: str | None, arguments: dict) -> dict:
    run = run_directory(project, run_id if run_id is not None else latest_view_run(project))
    if action == 'export_status':
        return export_status(run, arguments['job_id'], arguments['wait_seconds'])
    return command_view(run, action, arguments)
