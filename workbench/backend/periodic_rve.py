"""Translation-only periodicity of first-order volume meshes, including grain labels."""

from collections import defaultdict
from pathlib import Path
import math
import shutil

import gmsh
import numpy as np

from locale_messages import tr
from mesh import gmsh_model


def _boundary_facets(tags, sides, side_masks):
    mesh = gmsh.model.mesh
    for _, entity in gmsh.model.getEntities(3):
        kinds = mesh.getElementTypes(3, entity)
        if not len(kinds):
            continue
        physical = gmsh.model.getPhysicalGroupsForEntity(3, entity)
        if len(physical) != 1:
            raise ValueError(tr(f'Области {entity} нужна одна физическая метка зерна.',
                                f'Volume {entity} needs one physical grain label.'))
        group = gmsh.model.getPhysicalName(3, int(physical[0])) or f'3:{physical[0]}'
        for kind in kinds:
            if kind not in (4, 5):
                raise ValueError(tr('Поддерживаются объёмные элементы Tet4 и Hex8.',
                                    'Supported volume elements are Tet4 and Hex8.'))
            width = 3 if kind == 4 else 4
            faces = tags.searchsorted(mesh.getElementFaceNodes(int(kind), width, entity)).reshape(-1, width)
            for axis, pair in enumerate(sides):
                for side, facets in enumerate(pair):
                    on_side = side_masks[axis][side][faces].all(axis=1)
                    for face in np.sort(faces[on_side], axis=1):
                        key = tuple(face)
                        if key in facets:
                            raise ValueError(tr('На границе ячейки есть наложенные фасеты.',
                                                'Cell boundary facets overlap.'))
                        facets[key] = group


def _node_pairs(points, low_ids, high_ids, axis, length, tolerance):
    tangential = (axis + 1) % 3
    targets = np.asarray(high_ids)[np.argsort(points[high_ids, tangential])]
    sort_keys = points[targets, tangential]
    matches = {}
    translation = np.eye(3)[axis] * length
    maximum = 0.
    for node in low_ids:
        target = points[node] + translation
        start, end = sort_keys.searchsorted(target[tangential] - tolerance), sort_keys.searchsorted(
            target[tangential] + tolerance, side='right')
        candidates = targets[start:end]
        distances = np.max(np.abs(points[candidates] - target), axis=1)
        matched = candidates[distances <= tolerance]
        if len(matched) != 1:
            raise ValueError(tr(f'Ось {"XYZ"[axis]}: у узла нет единственной пары в заданном допуске.',
                                f'Axis {"XYZ"[axis]}: a node has no unique match within tolerance.'))
        matches[node] = matched[0]
        maximum = max(maximum, float(distances[distances <= tolerance][0]))
    if set(matches.values()) != set(high_ids) or len(matches) != len(high_ids):
        raise ValueError(tr('Соответствие узлов не взаимно однозначно.', 'Node pairing is not bijective.'))
    return matches, maximum


def audit(path: Path, tolerance: float | None = None):
    """Report each seam and return corrected coordinates keyed by original Gmsh node tag."""
    with gmsh_model(path):
        mesh = gmsh.model.mesh
        tags, xyz, _ = mesh.getNodes()
        order = tags.argsort()
        tags = tags[order]
        points = xyz.reshape(-1, 3)[order]
        if not len(tags) or not np.isfinite(points).all():
            raise ValueError(tr('Нет узлов с конечными координатами.', 'No finite mesh coordinates.'))
        low, high = points.min(axis=0), points.max(axis=0)
        lengths = high - low
        if tolerance is None:
            tolerance = float(lengths.max()) * 1e-8
        if type(tolerance) not in (int, float) or not math.isfinite(tolerance) or not 0 < tolerance < lengths.min()/2:
            raise ValueError(tr('Допуск должен быть положительным и меньше половины кратчайшего ребра.',
                                'Tolerance must be positive and smaller than half the shortest edge.'))
        masks = [(points[:, a] - low[a] <= tolerance, high[a] - points[:, a] <= tolerance) for a in range(3)]
        sides = [[{}, {}] for _ in range(3)]
        _boundary_facets(tags, sides, masks)

    axes = []
    neighbours = defaultdict(set)
    for axis, (left, right) in enumerate(sides):
        nodes = [np.flatnonzero(mask) for mask in masks[axis]]
        for facet_set, ids in zip((left, right), nodes):
            if not facet_set or set(ids) != {node for face in facet_set for node in face}:
                raise ValueError(tr(f'На грани {"XYZ"[axis]} не все узлы входят в объёмные фасеты.',
                                    f'Face {"XYZ"[axis]} is missing volume facets for boundary nodes.'))
        pairs, maximum = _node_pairs(points, *nodes, axis, lengths[axis], tolerance)
        if len(left) != len(right):
            raise ValueError(tr(f'Ось {"XYZ"[axis]}: число фасет на встречных гранях различается.',
                                f'Axis {"XYZ"[axis]}: opposite facet counts differ.'))
        for face, owner in left.items():
            other = right.get(tuple(sorted(pairs[node] for node in face)))
            if other is None:
                raise ValueError(tr(f'Ось {"XYZ"[axis]}: разбиение встречных граней различается.',
                                    f'Axis {"XYZ"[axis]}: opposite facet connectivity differs.'))
            if owner != other:
                raise ValueError(tr(f'Ось {"XYZ"[axis]}: на шве разные метки зёрен «{owner}» и «{other}».',
                                    f'Axis {"XYZ"[axis]}: seam grain labels differ: "{owner}" and "{other}".'))
        for a, b in pairs.items():
            neighbours[a].add(b)
            neighbours[b].add(a)
        axes.append(dict(axis='XYZ'[axis], nodes=len(pairs), facets=len(left), max_gap=maximum))

    unseen = set(neighbours)
    updates = {}
    while unseen:
        start = unseen.pop()
        members, pending = [start], [start]
        while pending:
            fresh = neighbours[pending.pop()] & unseen
            unseen.difference_update(fresh)
            pending.extend(fresh)
            members.extend(fresh)
        signatures = np.column_stack([np.where(hi[members], 1, np.where(lo[members], -1, 0)) for lo, hi in masks])
        if (not (abs(signatures) == abs(signatures[0])).all()
                or len(members) != 2**np.count_nonzero(signatures[0])
                or len(set(map(tuple, signatures))) != len(members)):
            raise ValueError(tr('Неполный периодический класс узлов на грани, ребре или в углу.',
                                'Incomplete periodic node class on a face, edge or corner.'))
        # Keep identical components bit-for-bit, including classes of four on edges.
        original = points[members]
        mean = original[0] + np.mean(original - original[0], axis=0)
        exact = np.where(signatures < 0, low, np.where(signatures > 0, high, mean))
        for index in np.flatnonzero((original != exact).any(axis=1)):
            updates[int(tags[members[index]])] = exact[index]
    grains = sorted({group for left, _ in sides for group in left.values()})
    return dict(tolerance=tolerance, axes=axes, grains=grains, moved_nodes=len(updates),
                max_gap=max(item['max_gap'] for item in axes)), updates


def write_aligned(source: Path, destination: Path, updates):
    """Change only node coordinates in the Workbench's ASCII MSH 4.1 copy."""
    with source.open('rb') as inp, destination.open('wb') as out:
        for line in inp:
            out.write(line)
            if line.strip() == b'$Nodes':
                break
        else:
            raise ValueError(tr('Раздел узлов MSH не найден.', 'MSH Nodes section is missing.'))
        header = inp.readline()
        out.write(header)
        for _ in range(int(header.split()[0])):
            block = inp.readline()
            out.write(block)
            count = int(block.split()[3])
            nodes = []
            while len(nodes) < count:
                line = inp.readline()
                if not line:
                    raise ValueError('Incomplete MSH node block')
                nodes.extend(map(int, line.split()))
                out.write(line)
            for node in nodes:
                line = inp.readline()
                if node in updates:
                    coords = [format(v, '.17g').encode('ascii') for v in updates[node]]
                    line = b' '.join(coords + line.split()[3:]) + b'\n'
                out.write(line)
        shutil.copyfileobj(inp, out)
    with gmsh_model(destination):
        mesh = gmsh.model.mesh
        minimum = float(np.min([mesh.getElementQualities(ids, 'minDetJac').min()
                               for ids in mesh.getElements(3)[1] if len(ids)]))
    if not math.isfinite(minimum) or minimum <= 0:
        raise ValueError(tr('Выравнивание нарушает положительность якобиана элемента.',
                            'Alignment produces a nonpositive element Jacobian.'))
    return minimum
