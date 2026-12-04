"""Read and generate meshes for a project. Imports retain Gmsh group names."""

from base64 import b64encode
from bisect import bisect_right
from collections import Counter
from contextlib import contextmanager
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from threading import Lock

import gmsh
import numpy as np


from locale_messages import tr


GMSH_LOCK = Lock()
SIMPLEX_NAMES = {'Tetrahedron 4', 'Triangle 3'}


def cell_facets(dimension: int):
    """Yield node tags per cell and per local facet in Gmsh element order."""
    mesh = gmsh.model.mesh
    for kind in mesh.getElementTypes(dimension):
        if kind not in (2, 3, 4, 5):
            continue
        corners = {2: 3, 3: 4, 4: 4, 5: 8}[kind]
        cells = mesh.getElementsByType(kind)[1].reshape(-1, corners)
        if dimension == 2:
            faces = mesh.getElementEdgeNodes(kind).reshape(len(cells), corners, 2)
        else:
            width = 3 if kind == 4 else 4
            faces = mesh.getElementFaceNodes(kind, width).reshape(len(cells), -1, width)
        yield cells, faces


@contextmanager
def gmsh_model(path: Path | None = None):
    with GMSH_LOCK:
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber('General.Terminal', 0)
            if path is None:
                gmsh.model.add('generated')
            else:
                gmsh.open(str(path))
            yield
        finally:
            gmsh.finalize()


def import_mesh(source: Path, destination: Path) -> dict:
    if source.suffix.lower() != '.msh' or not source.is_file():
        raise ValueError(tr('Выберите существующий файл Gmsh .msh.', 'Choose an existing Gmsh .msh file.'))
    with source.open('rb') as stream:
        is_ascii_41 = stream.readline().strip() == b'$MeshFormat' and stream.readline().split()[:2] == [b'4.1', b'0']
    if is_ascii_41:
        shutil.copyfile(source, destination)
    else:
        with gmsh_model(source):
            gmsh.option.setNumber('Mesh.Binary', 0)
            gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
            gmsh.option.setNumber('Mesh.SaveAll', 1)
            gmsh.write(str(destination))
    return describe_mesh(destination)


def _without_surface_tag(data: bytes, tag: int) -> bytes:
    """Remove one physical tag from the surface entities of an ASCII MSH 4.1."""
    start = re.search(rb'^\$Entities\r?\n', data, re.MULTILINE)
    end = re.compile(rb'^\$EndEntities\b', re.MULTILINE).search(data, start.end()) if start else None
    if start is None or end is None:
        raise ValueError(tr('В MSH отсутствует раздел Entities.', 'The MSH file lacks its Entities section.'))
    entries = data[start.end():end.start()].splitlines(keepends=True)
    points, curves, surfaces, _ = map(int, entries[0].split())
    first = 1 + points + curves
    key = str(tag).encode('ascii')
    for index in range(first, first + surfaces):
        line = entries[index]
        fields = line.split()
        stop = 8 + int(fields[7])
        tags = fields[8:stop]
        if key in tags:
            tags = [value for value in tags if value != key]
            ending = b'\r\n' if line.endswith(b'\r\n') else b'\n'
            entries[index] = b' '.join([*fields[:7], str(len(tags)).encode('ascii'), *tags, *fields[stop:]]) + ending
    return data[:start.end()] + b''.join(entries) + data[end.start():]


def write_surface_names(source: Path, destination: Path, names: dict[int, str], *, remove: int | None = None) -> None:
    """Edit physical surface labels while preserving nodes, elements and data sections."""
    data = source.read_bytes()
    if remove is not None:
        data = _without_surface_tag(data, remove)
    start = re.search(rb'^\$PhysicalNames\r?\n', data, re.MULTILINE)
    if start:
        end = re.compile(rb'^\$EndPhysicalNames(?:\r?\n|\Z)', re.MULTILINE).search(data, start.end())
        if end is None:
            raise ValueError(tr('Повреждён раздел физических имён MSH.', 'Invalid physical names section in the MSH file.'))
        offset, tail = start.start(), end.end()
        count, *entries = data[start.end():end.start()].splitlines(keepends=True)
        if int(count) != len(entries):
            raise ValueError(tr('Повреждён раздел физических имён MSH.', 'Invalid physical names section in the MSH file.'))
    else:
        header = re.search(rb'^\$EndMeshFormat\r?\n', data, re.MULTILINE)
        if header is None:
            raise ValueError(tr('Повреждён заголовок MSH.', 'Invalid MSH header.'))
        offset = tail = header.end()
        entries = []
    replacements = {str(tag).encode('ascii'): f'2 {tag} "{name}"\n'.encode('utf-8') for tag, name in names.items()}
    updated = []
    removed = str(remove).encode('ascii') if remove is not None else None
    for previous in entries:
        dimension, tag, _ = previous.split(maxsplit=2)
        if dimension == b'2' and tag == removed:
            continue
        updated.append(replacements.pop(tag, previous) if dimension == b'2' else previous)
    updated.extend(replacements.values())
    section = b'$PhysicalNames\n' + str(len(updated)).encode('ascii') + b'\n' + b''.join(updated) + b'$EndPhysicalNames\n'
    destination.write_bytes(data[:offset] + section + data[tail:])


def duplicate_surface_groups(info: dict) -> dict[str, list[str]]:
    """Find physical groups whose surface entities are fully covered by other groups."""
    if info['dimension'] != 3:
        return {}
    counts = Counter(group['name'] for group in info['groups'] if group['dimension'] == 2)
    surface_names = {name for name, count in counts.items() if count == 1}
    memberships: dict[str, set[int]] = {}
    neighbors: dict[str, set[str]] = {}
    for face in info['surface']:
        names = surface_names.intersection(face['groups'])
        for name in names:
            memberships.setdefault(name, set()).add(face['entity'])
            neighbors.setdefault(name, set()).update(names - {name})
    duplicates = {}
    for name, entities in memberships.items():
        covering = sorted(candidate for candidate in neighbors[name] if memberships[candidate] <= entities)
        if covering and set.union(*(memberships[candidate] for candidate in covering)) == entities:
            duplicates[name] = covering
    return duplicates


def remove_duplicate_surface_group(source: Path, destination: Path, group: str) -> dict:
    """Write a mesh without the selected redundant physical group."""
    info = describe_mesh(source)
    matches = [item for item in info['groups'] if item['dimension'] == 2 and item['name'] == group]
    if len(matches) != 1:
        raise ValueError(tr(f'Укажите уникальное имя группы граней. Группа {group!r} не найдена однозначно.',
                            f'Specify a unique face group. Could not identify {group!r} unambiguously.'))
    covering = duplicate_surface_groups(info).get(group)
    if not covering:
        raise ValueError(tr(f'Группу {group!r} нельзя удалить как дубль. Другие группы не повторяют её целиком.',
                            f'Cannot remove {group!r} as a duplicate. Other groups do not cover it in full.'))
    tag = int(matches[0]['id'].split(':')[1])
    write_surface_names(source, destination, {}, remove=tag)
    return {'removed_group': group, 'covered_by': covering}


def subdivide_hex8(source: Path, destination: Path) -> dict:
    """Split each existing Hex8 into eight children with the same region and faces."""
    with gmsh_model(source):
        mesh = gmsh.model.mesh
        if list(mesh.getElementTypes(3)) != [5]:
            raise ValueError(tr('Подразделение доступно для объёмных сеток только из Hex8.',
                                'Subdivision requires a 3D mesh consisting entirely of Hex8.'))
        count = len(mesh.getElementsByType(5)[0])

        def memberships():
            return {(dim, tag): (gmsh.model.getPhysicalName(dim, tag), tuple(gmsh.model.getEntitiesForPhysicalGroup(dim, tag)))
                    for dim, tag in gmsh.model.getPhysicalGroups()}

        original_groups = memberships()
        gmsh.option.setNumber('Mesh.SecondOrderLinear', 1)
        mesh.refine()
        tags = mesh.getElementsByType(5)[0]
        if len(tags) != 8 * count or list(mesh.getElementTypes(3)) != [5] or memberships() != original_groups:
            raise RuntimeError(tr('Не удалось подразделить все Hex8 с сохранением физических групп.',
                                  'Could not subdivide every Hex8 while preserving its physical groups.'))
        determinant = float(np.min(mesh.getElementQualities(tags, 'minDetJac')))
        if not math.isfinite(determinant) or determinant <= 0:
            raise ValueError(tr('После подразделения найдены вырожденные или перевёрнутые Hex8.',
                                'Degenerate or inverted Hex8 found after subdivision.'))
        gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
        gmsh.option.setNumber('Mesh.Binary', 0)
        gmsh.option.setNumber('Mesh.SaveAll', 1)
        grains = [{'group': name or f'3:{tag}',
                   'elements': sum(len(mesh.getElementsByType(5, entity)[0]) for entity in entities)}
                  for (dimension, tag), (name, entities) in original_groups.items() if dimension == 3]
        gmsh.write(str(destination))
    return {'operation': 'subdivide', 'previous_elements': count, 'minimum_jacobian_determinant': determinant,
            'grains': grains}


def _surface_volume_groups(names: dict, facet_keys: list[list[tuple[int, ...]]]) -> dict:
    owners = dict.fromkeys(key for surface in facet_keys for key in surface)
    if not owners:
        return owners
    unmatched = set(owners)
    for _, volume in gmsh.model.getEntities(3):
        tags = gmsh.model.getPhysicalGroupsForEntity(3, volume)
        group = names[(3, int(tags[0]))] if len(tags) == 1 else None
        for kind in gmsh.model.mesh.getElementTypes(3, volume):
            for corners in (3, 4):
                nodes = gmsh.model.mesh.getElementFaceNodes(int(kind), corners, volume, primary=True).tolist()
                for offset in range(0, len(nodes), corners):
                    key = tuple(sorted(nodes[offset:offset+corners]))
                    if key in unmatched:
                        owners[key] = group
                        unmatched.remove(key)
                    elif key in owners:
                        # A shared interior facet has no unique exterior owner.
                        owners[key] = None
    return owners


def describe_mesh(path: Path, *, with_volume_groups: bool = False) -> dict:
    with gmsh_model(path):
        tags, coords, _ = gmsh.model.mesh.getNodes()
        if not len(tags):
            raise ValueError(tr('В сетке нет узлов.', 'The mesh has no nodes.'))
        points = {int(tag): coords[3*i:3*i+3].tolist() for i, tag in enumerate(tags)}
        names = {}
        for dim, tag in gmsh.model.getPhysicalGroups():
            names[(dim, tag)] = gmsh.model.getPhysicalName(dim, tag) or f'{dim}:{tag}'
        groups = [
            {'id': f'{dim}:{tag}', 'name': name, 'dimension': dim}
            for (dim, tag), name in sorted(names.items())
        ]
        surface = []
        facet_keys = []
        for _, tag in gmsh.model.getEntities(2):
            physical = gmsh.model.getPhysicalGroupsForEntity(2, tag)
            group_names = [names[(2, int(p))] for p in physical]
            types, _, nodes = gmsh.model.mesh.getElements(2, tag)
            facets = []
            keys = []
            for kind, sequence in zip(types, nodes):
                _, _, _, count, _, corners = gmsh.model.mesh.getElementProperties(int(kind))
                if corners not in (3, 4):
                    continue
                for offset in range(0, len(sequence), count):
                    facet = sequence[offset:offset+corners].tolist()
                    facets.append([points[node] for node in facet])
                    if with_volume_groups:
                        keys.append(tuple(sorted(facet)))
            if facets:
                surface.append({'entity': tag, 'groups': group_names, 'facets': facets})
                facet_keys.append(keys)

        types, elements, _ = gmsh.model.mesh.getElements(3)
        dimension = 3 if len(types) else 2
        if dimension == 2:
            types, elements, _ = gmsh.model.mesh.getElements(2)
        counts = {gmsh.model.mesh.getElementProperties(int(kind))[0]: len(block) for kind, block in zip(types, elements)}
        if not surface and counts and dimension == 3:
            faces = Counter()
            for kind in types:
                for corners in (3, 4):
                    nodes = gmsh.model.mesh.getElementFaceNodes(int(kind), corners, primary=True)
                    faces.update(tuple(sorted(map(int, nodes[i:i+corners]))) for i in range(0, len(nodes), corners))
            facets = []
            keys = []
            for kind in types:
                for corners in (3, 4):
                    nodes = gmsh.model.mesh.getElementFaceNodes(int(kind), corners, primary=True)
                    for i in range(0, len(nodes), corners):
                        face = list(map(int, nodes[i:i+corners]))
                        key = tuple(sorted(face))
                        if faces[key] == 1:
                            facets.append([points[node] for node in face])
                            if with_volume_groups:
                                keys.append(key)
            surface.append({'entity': 0, 'groups': [], 'facets': facets})
            facet_keys.append(keys)
        if with_volume_groups and dimension == 3:
            owners = _surface_volume_groups(names, facet_keys)
            for face, keys in zip(surface, facet_keys):
                face['volume_groups'] = [owners[key] for key in keys]
        coordinates = coords.reshape(-1, 3)
        bounds = [*coordinates.min(axis=0).tolist(), *coordinates.max(axis=0).tolist()]
        unsupported = [gmsh.model.mesh.getElementProperties(int(k))[0] for k in gmsh.model.mesh.getElementTypes()
                       if k not in (1, 2, 3, 4, 5)]
        sizing = {}
        if SIMPLEX_NAMES.intersection(counts) and not unsupported:
            radius = min(float(gmsh.model.mesh.getElementQualities(block, 'innerRadius').min()) for block in elements)
            sizing['minimum_cell_inradius'] = radius if math.isfinite(radius) else 0.0
        return {'nodes': len(points), 'elements': sum(counts.values()), 'types': counts, 'dimension': dimension,
                'groups': groups, 'surface': surface, 'bounds': bounds, 'unsupported_types': unsupported, **sizing}


def section_mesh(path: Path) -> dict:
    """Pack Hex8 records followed by Tet4 records, each with a final region ID."""
    with gmsh_model(path):
        kinds = set(gmsh.model.mesh.getElementTypes(3))
        if not kinds or not kinds <= {4, 5}:
            raise ValueError(tr('Для сечения нужны объёмные элементы Tet4 или Hex8.',
                                'A section requires Tet4 or Hex8 volume elements.'))
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)
        coordinates = xyz.reshape(-1, 3)[order]
        sorted_tags = tags[order]
        groups = []
        indices = {}
        blocks = {5: [], 4: []}
        for _, tag in gmsh.model.getEntities(3):
            physical = gmsh.model.getPhysicalGroupsForEntity(3, tag)
            name = None
            if len(physical) == 1:
                name = gmsh.model.getPhysicalName(3, int(physical[0])) or f'3:{physical[0]}'
            if name not in indices:
                indices[name] = len(groups)
                groups.append(name)
            for kind, corners in ((5, 8), (4, 4)):
                nodes = gmsh.model.mesh.getElementsByType(kind, tag)[1]
                if len(nodes):
                    block = np.empty((len(nodes) // corners, corners + 1), dtype='<u4')
                    block[:, :-1] = np.searchsorted(sorted_tags, nodes).reshape(-1, corners)
                    block[:, -1] = indices[name]
                    blocks[kind].append(block)
        records = blocks[5] + blocks[4]
        used = np.unique(np.concatenate([block[:, :-1].ravel() for block in records]))
        bounds = coordinates[used]
        return {
            'coordinates': b64encode(coordinates.astype('<f8', copy=False).tobytes()).decode('ascii'),
            'elements': b64encode(b''.join(block.tobytes() for block in records)).decode('ascii'),
            'tetrahedra': sum(len(block) for block in blocks[4]),
            'groups': groups,
            'bounds': [*bounds.min(axis=0).tolist(), *bounds.max(axis=0).tolist()],
        }


def element_edge_lengths(path: Path) -> dict | None:
    """Measure each distinct edge of the top-dimensional elements once."""
    with gmsh_model(path):
        mesh = gmsh.model.mesh
        kinds = mesh.getElementTypes(3)
        if not len(kinds):
            kinds = mesh.getElementTypes(2)
        blocks = [mesh.getElementEdgeNodes(int(kind), primary=True).reshape(-1, 2) for kind in kinds]
        if not blocks:
            return None
        edges = np.concatenate(blocks)
        if not len(edges):
            return None
        edges.sort(axis=1)
        edges = np.unique(edges, axis=0)
        tags, xyz, _ = mesh.getNodes()
    order = np.argsort(tags)
    indices = order[np.searchsorted(tags[order], edges)]
    coords = xyz.reshape(-1, 3)
    delta = coords[indices[:, 1]] - coords[indices[:, 0]]
    lengths = np.hypot(np.hypot(delta[:, 0], delta[:, 1]), delta[:, 2])
    return {'count': len(lengths), 'min': float(np.min(lengths)), 'median': float(np.median(lengths)),
            'max': float(np.max(lengths))}


def split_voxel_layers(source: Path, destination: Path, axis: str, after_layer: int) -> dict:
    groups = partition_voxel_layers(source, destination, axis, [after_layer])
    lower, upper = groups
    return {'lower_group': lower['group'], 'upper_group': upper['group'],
            'lower_elements': lower['elements'], 'upper_elements': upper['elements']}


def partition_voxel_layers(source: Path, destination: Path, axis: str, after_layers: list[int],
                           names: list[str] | None = None) -> list[dict]:
    """Assign existing Hex8 cells to bands between node planes without remeshing."""
    if (axis not in ('x', 'y', 'z') or not after_layers
            or any(type(cut) is not int or cut < 1 for cut in after_layers)
            or sorted(set(after_layers)) != after_layers):
        raise ValueError(tr('Укажите ось x/y/z и возрастающий список номеров слоёв без повторов.',
                            'Specify an x/y/z axis and an increasing list of distinct layer numbers.'))
    with gmsh_model(source):
        volumes = gmsh.model.getEntities(3)
        physical = gmsh.model.getPhysicalGroups(3)
        if len(volumes) != 1 or len(physical) != 1:
            raise ValueError(tr('Нужна сетка с одной объёмной группой.', 'The mesh must have a single volume group.'))
        entity = volumes[0][1]
        lower = gmsh.model.getPhysicalName(*physical[0])
        kinds, tags, nodes = gmsh.model.mesh.getElements(3, entity)
        if list(kinds) != [5] or not lower:
            raise ValueError(tr('Нужна сетка Hex8 с именованной объёмной группой.',
                                'A Hex8 mesh with a named volume group is required.'))
        node_tags, xyz, _ = gmsh.model.mesh.getNodes()
        positions = dict(zip(node_tags, xyz['xyz'.index(axis)::3]))
        coordinates = sorted(set(positions.values()))
        span = coordinates[-1] - coordinates[0]
        scale = max(abs(coordinates[0]), abs(coordinates[-1]))
        tolerance = max(span * 1e-8, 8 * math.ulp(scale))
        planes = {coordinates[0]: 0}
        layer = 0
        for previous, value in zip(coordinates, coordinates[1:]):
            layer += value - previous > tolerance
            planes[value] = layer
        if after_layers[-1] >= layer:
            raise ValueError(tr(f'Номера разделяющих слоёв должны быть от 1 до {layer - 1}.',
                                f'Separating layer numbers must be between 1 and {layer - 1}.'))
        if names is None:
            names = [lower, 'rotated_layers' if lower == 'upper_layers' else 'upper_layers']
        band_tags = [[] for _ in names]
        band_nodes = [[] for _ in names]
        for index, tag in enumerate(tags[0]):
            connectivity = nodes[0][8 * index:8 * (index + 1)]
            indices = sorted(planes[positions[node]] for node in connectivity)
            bottom = indices[0]
            if indices != [bottom] * 4 + [bottom + 1] * 4:
                raise ValueError(tr('Элементы Hex8 должны лежать между соседними плоскостями слоёв.',
                                    'Hex8 elements must lie between adjacent layer planes.'))
            band = bisect_right(after_layers, bottom)
            band_tags[band].append(tag)
            band_nodes[band].extend(connectivity)
        if any(not members for members in band_tags):
            raise ValueError(tr('Каждая подобласть должна содержать элементы Hex8.',
                                'Each subregion must contain Hex8 elements.'))
        if names[0] != lower:
            gmsh.model.removePhysicalName(lower)
            gmsh.model.setPhysicalName(*physical[0], names[0])
        for name, members, connectivity in zip(names[1:], band_tags[1:], band_nodes[1:]):
            new_entity = gmsh.model.addDiscreteEntity(3)
            gmsh.model.mesh.removeElements(3, entity, members)
            gmsh.model.mesh.addElementsByType(new_entity, 5, members, connectivity)
            gmsh.model.addPhysicalGroup(3, [new_entity], name=name)
        gmsh.option.setNumber('Mesh.Binary', 0)
        gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
        gmsh.option.setNumber('Mesh.SaveAll', 1)
        gmsh.write(str(destination))
    return [{'group': name, 'elements': len(members)} for name, members in zip(names, band_tags)]


def generate_cube(command: str, destination: Path, size: float, divisions: int, *, shear_patch: bool = False) -> dict:
    if not math.isfinite(size) or size <= 0 or not 1 <= divisions <= 28:
        raise ValueError(tr('Сторона должна быть больше нуля. Допустимо от 1 до 28 элементов вдоль каждой оси.', 'Side length must be positive. Use 1 to 28 elements along each axis.'))
    tolerance = max(size * 1e-6, 1e-7)
    if size <= 10 * tolerance:
        raise ValueError(tr('Сторона куба слишком мала для допуска Gmsh.', 'The cube side length is below the Gmsh tolerance.'))
    physical = []
    for ax, axis in enumerate('xyz'):
        for direction, position in (('min', 0.0), ('max', size)):
            minimum = [-tolerance] * 3
            maximum = [size + tolerance] * 3
            minimum[ax] = position - tolerance
            maximum[ax] = position + tolerance
            box = ', '.join(map(str, minimum + maximum))
            group = f'{axis}{direction}'
            name = {'xmin': 'left', 'xmax': 'right'}.get(group, group) if shear_patch else group
            physical.extend([f'{group}() = Surface In BoundingBox{{{box}}};',
                             f'Physical Surface("{name}") = {{{group}()}};'])
    with tempfile.TemporaryDirectory(prefix='fem-gmsh-') as scratch:
        definition = Path(scratch) / 'cube.geo'
        definition.write_text('\n'.join([
            'SetFactory("OpenCASCADE");', f'Box(1) = {{0, 0, 0, {size}, {size}, {size}}};',
            f'Transfinite Curve {{:}} = {divisions + 1};', 'Transfinite Surface {:};',
            'Recombine Surface {:};', 'Transfinite Volume {:};',
            *physical, 'Physical Volume("body") = {1};',
            'Mesh.MshFileVersion = 4.1;', 'Mesh.Binary = 0;',
        ]), encoding='utf-8')
        completed = subprocess.run([command, str(definition), '-3', '-format', 'msh4', '-o', str(destination), '-v', '2'],
                                   capture_output=True, text=True, timeout=90)
        if completed.returncode or not destination.is_file():
            raise RuntimeError(completed.stderr.strip() or tr('Gmsh не создал сетку.', 'Gmsh could not generate a mesh.'))
    mesh = describe_mesh(destination)
    if mesh['elements'] != divisions ** 3 or len([g for g in mesh['groups'] if g['dimension'] == 2]) != 6:
        raise RuntimeError(tr('Gmsh не создал ожидаемую сетку Hex8 с шестью группами граней.', 'Gmsh did not generate the expected Hex8 mesh with six face groups.'))
    return mesh
