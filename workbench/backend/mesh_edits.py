"""Reassign or remove Hex8 elements, retaining the original nodes and named boundaries."""

from collections import Counter, defaultdict
from dataclasses import dataclass
import heapq
from itertools import product
import math
from pathlib import Path

import gmsh
import numpy as np

from cad_recipe import AddGrains, BimodalGrains, ConfiguredMeshGrains, InclusionShape, MeshGrains, SineCut
from locale_messages import tr
from mesh import gmsh_model


HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
HEX_CORNERS = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                        (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)])


@dataclass
class BoundaryBlock:
    dimension: int
    names: tuple[str, ...]
    kind: int
    connectivity: np.ndarray


@dataclass
class HexMesh:
    node_tags: np.ndarray
    coordinates: np.ndarray
    tags: np.ndarray
    connectivity: np.ndarray
    groups: np.ndarray
    boundaries: list[BoundaryBlock]


def _read(source: Path) -> HexMesh:
    with gmsh_model(source):
        types = gmsh.model.mesh.getElementTypes(3)
        if list(types) != [5]:
            raise ValueError(tr('Редактирование требует объёмную сетку Hex8.',
                                'Mesh editing requires a 3D Hex8 mesh.'))
        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        tags, connectivity, groups = [], [], []
        boundaries = []
        for dim, entity in gmsh.model.getEntities():
            physical = gmsh.model.getPhysicalGroupsForEntity(dim, entity)
            names = tuple(gmsh.model.getPhysicalName(dim, int(tag)) or f'{dim}:{tag}' for tag in physical)
            if dim == 3:
                element_tags, cells = gmsh.model.mesh.getElementsByType(5, entity)
                if not len(element_tags):
                    continue
                if len(names) > 1:
                    raise ValueError(tr('У каждого Hex8 должна быть одна объёмная группа.',
                                        'Each Hex8 can belong to only one volume group.'))
                tags.extend(element_tags.tolist())
                connectivity.extend(cells.tolist())
                groups.extend([names[0] if names else 'body'] * len(element_tags))
            else:
                kinds, _, cells = gmsh.model.mesh.getElements(dim, entity)
                for kind, nodes in zip(kinds, cells):
                    if len(nodes):
                        count = gmsh.model.mesh.getElementProperties(int(kind))[3]
                        boundaries.append(BoundaryBlock(dim, names, int(kind), nodes.reshape(-1, count)))
    order = np.argsort(tags)
    return HexMesh(node_tags, coordinates.reshape(-1, 3), np.asarray(tags)[order],
                   np.asarray(connectivity).reshape(-1, 8)[order], np.asarray(groups, dtype=object)[order], boundaries)


def _centers_and_volumes(mesh: HexMesh) -> tuple[np.ndarray, np.ndarray]:
    node_order = np.argsort(mesh.node_tags)
    positions = np.searchsorted(mesh.node_tags, mesh.connectivity, sorter=node_order)
    vertices = mesh.coordinates[node_order[positions]]
    centers = vertices.mean(axis=1)
    # Gauss 2×2×2 integrates the Jacobian of the first-order hexahedron.
    vertices -= centers[:, None, :]
    volumes = np.zeros(len(mesh.tags))
    for xi in product((-1 / math.sqrt(3), 1 / math.sqrt(3)), repeat=3):
        factors = 1 + HEX_CORNERS * xi
        derivatives = np.column_stack([
            HEX_CORNERS[:, d] * np.prod(factors[:, [i for i in range(3) if i != d]], axis=1) / 8
            for d in range(3)
        ])
        determinant = np.linalg.det(vertices.transpose(0, 2, 1) @ derivatives)
        if not np.all(np.isfinite(determinant) & (determinant > 0)):
            raise ValueError(tr('В исходной сетке есть вырожденный или перевёрнутый Hex8.',
                                'The input mesh has a degenerate or inverted Hex8.'))
        volumes += determinant
    return centers, volumes


def _topology(connectivity: np.ndarray) -> tuple[dict, list[list[int]]]:
    faces = {}
    adjacency = [[] for _ in connectivity]
    for index, cell in enumerate(connectivity.tolist()):
        for local in HEX_FACES:
            nodes = tuple(cell[i] for i in local)
            key = tuple(sorted(nodes))
            if key not in faces:
                faces[key] = [(index, nodes)]
                continue
            first = faces[key]
            if len(first) != 1:
                raise ValueError(tr('Одна грань принадлежит более чем двум Hex8.',
                                    'A face is shared by more than two Hex8 elements.'))
            neighbor = first[0][0]
            adjacency[neighbor].append(index)
            adjacency[index].append(neighbor)
            first.append((index, nodes))
    return faces, adjacency


def _grain_names(count: int, occupied) -> list[str]:
    result = []
    number = 1
    while len(result) < count:
        name = f'grain_{number:04d}'
        if name not in occupied:
            result.append(name)
        number += 1
    return result


def _seed(available: np.ndarray, centers: np.ndarray, used: list[int], rng) -> int:
    candidates = np.flatnonzero(available)
    if not used:
        return int(rng.choice(candidates))
    distance = np.full(len(candidates), np.inf)
    for index in used:
        distance = np.minimum(distance, np.sum((centers[candidates] - centers[index]) ** 2, axis=1))
    # Seed among distant cells, retaining randomness and avoiding clusters.
    pool = min(len(candidates), max(1, len(candidates) // 8))
    return int(rng.choice(candidates[np.argpartition(distance, -pool)[-pool:]]))


def _remains_connected(cell: int, owner: int, assigned: np.ndarray, adjacency: list[list[int]]) -> bool:
    # A removal is safe iff the donor's neighbors can still reach one another.
    neighbors = [index for index in adjacency[cell] if assigned[index] == owner]
    if len(neighbors) < 2:
        return bool(neighbors)
    pending = set(neighbors[1:])
    queue = [neighbors[0]]
    seen = {cell, neighbors[0]}
    for current in queue:
        for index in adjacency[current]:
            if index not in seen and assigned[index] == owner:
                seen.add(index)
                queue.append(index)
                pending.discard(index)
        if not pending:
            return True
    return False


def _balance_grain_volumes(assigned: np.ndarray, volumes: np.ndarray, adjacency: list[list[int]], rng) -> None:
    """Move boundary cells from larger grains to smaller neighbors, preserving connectivity."""
    totals = np.bincount(assigned, weights=volumes)
    target = float(volumes.sum()) / len(totals)
    tolerance = max(float(volumes.max()), 0.005 * target)
    for _ in range(12):
        moved = False
        for cell in rng.permutation(len(assigned)):
            owner = assigned[cell]
            if totals[owner] <= target + tolerance:
                continue
            neighbors = {assigned[index] for index in adjacency[cell]} - {owner}
            recipient = min(neighbors, key=lambda index: (totals[index], index), default=owner)
            volume = volumes[cell]
            if totals[recipient] >= target or totals[owner] - totals[recipient] <= volume:
                continue
            if _remains_connected(cell, owner, assigned, adjacency):
                assigned[cell] = recipient
                totals[owner] -= volume
                totals[recipient] += volume
                moved = True
        if not moved:
            break


def _partition(spec: MeshGrains, centers: np.ndarray, adjacency: list[list[int]], rng,
               *, balance_volumes: np.ndarray | None = None) -> np.ndarray:
    assigned = np.full(len(centers), -1)
    available = np.ones(len(centers), dtype=bool)
    seeds = []
    for _ in range(spec.count):
        index = _seed(available, centers, seeds, rng)
        seeds.append(index)
        available[index] = False
    front = [(0., site, group) for group, site in enumerate(seeds)]
    heapq.heapify(front)
    while front:
        distance, cell, group = heapq.heappop(front)
        if assigned[cell] >= 0:
            continue
        assigned[cell] = group
        for neighbor in adjacency[cell]:
            if assigned[neighbor] < 0:
                edge = float(np.linalg.norm(centers[neighbor] - centers[cell]))
                heapq.heappush(front, (distance + edge * rng.uniform(.72, 1.28), neighbor, group))
    if np.any(assigned < 0):
        raise ValueError(tr('В детали есть несвязные области без зерна. Используйте связную сетку.',
                            'A disconnected part received no seed. Use a connected mesh.'))
    if balance_volumes is not None:
        _balance_grain_volumes(assigned, balance_volumes, adjacency, rng)
    return np.asarray(_grain_names(spec.count, set()), dtype=object)[assigned]



def _grain_targets(spec: ConfiguredMeshGrains, volumes: np.ndarray) -> tuple[np.ndarray, int]:
    distribution = spec.distribution
    available = len(volumes)
    if isinstance(distribution, BimodalGrains):
        large, small = distribution.large_grains, distribution.small_grains
        _check_grain_count(large + small, available)
        coarse = distribution.coarse_fraction()
        return np.asarray([coarse / large] * large + [(1 - coarse) / small] * small), large

    count = distribution.grain_count
    if count is not None:
        _check_grain_count(count, available)
    if distribution.monocrystallinity == 1 or available == 1:
        return np.ones(1), 1
    # Without an exact count, infer it from the desired fraction and the resolution.
    mean_fraction = 1 / count if count is not None else max(distribution.mean_grain_fraction, 1 / available)
    if distribution.monocrystallinity == 0:
        count = count if count is not None else round(1 / mean_fraction)
        return np.full(count, 1 / count), 0
    fine_share = (1 - mean_fraction) * (1 - distribution.monocrystallinity)
    fine_count = count - 1 if count is not None else max(1, min(available - 1, round(fine_share / mean_fraction)))
    return np.asarray([1 - fine_share, *[fine_share / fine_count] * fine_count]), 1


def _check_grain_count(count: int, available: int) -> None:
    if count > available:
        raise ValueError(tr('Для заданного числа зёрен требуется больше элементов.',
                            'The requested grain count requires more elements.'))


def _balance_to_targets(assigned: np.ndarray, volumes: np.ndarray, adjacency: list[list[int]],
                        targets: np.ndarray, coarse_count: int, rng) -> None:
    excess = np.bincount(assigned, weights=volumes, minlength=len(targets)) - targets
    coarse_excess = float(excess[:coarse_count].sum())
    for _ in range(12):
        moved = False
        for cell in rng.permutation(len(assigned)):
            owner, volume = assigned[cell], volumes[cell]
            if excess[owner] <= 0:
                continue
            recipients = {assigned[index] for index in adjacency[cell] if excess[assigned[index]] < 0}
            gain, recipient, shift = 0., owner, 0.
            for neighbor in sorted(recipients):
                change = volume * (int(neighbor < coarse_count) - int(owner < coarse_count))
                # Account for the combined coarse volume as well as each grain's target.
                improvement = (abs(excess[owner]) - abs(excess[owner] - volume)
                               + abs(excess[neighbor]) - abs(excess[neighbor] + volume)
                               + abs(coarse_excess) - abs(coarse_excess + change))
                if improvement > gain + 1e-9 * volume:
                    gain, recipient, shift = improvement, neighbor, change
            if recipient != owner and _remains_connected(cell, owner, assigned, adjacency):
                assigned[cell] = recipient
                excess[owner] -= volume
                excess[recipient] += volume
                coarse_excess += shift
                moved = True
        if not moved:
            break


def _configured_partition(spec: ConfiguredMeshGrains, centers: np.ndarray, volumes: np.ndarray,
                          adjacency: list[list[int]], rng) -> tuple[np.ndarray, int]:
    fractions, coarse_count = _grain_targets(spec, volumes)
    count = len(fractions)
    names = np.asarray(_grain_names(count, set()), dtype=object)
    if count == 1:
        return np.full(len(centers), names[0], dtype=object), coarse_count
    # Every grain starts from one reserved cell. Small grains can continue growing between larger neighbors.
    if count <= 32:
        available = np.ones(len(centers), dtype=bool)
        seeds = []
        for _ in fractions:
            cell = _seed(available, centers, seeds, rng)
            available[cell] = False
            seeds.append(cell)
    else:
        seeds = rng.choice(len(centers), size=count, replace=False).tolist()
    if count == len(centers):
        return names[np.argsort(seeds)], coarse_count

    targets = fractions * volumes.sum()
    assigned = np.full(len(centers), -1)
    assigned[seeds] = np.arange(count)
    totals = volumes[seeds].copy()
    fronts = [[] for _ in fractions]

    def extend(group: int, distance: float, cell: int) -> None:
        for neighbor in adjacency[cell]:
            if assigned[neighbor] == -1:
                step = float(np.linalg.norm(centers[neighbor] - centers[cell]))
                heapq.heappush(fronts[group], (distance + step * rng.uniform(.72, 1.28), neighbor))

    for group, seed in enumerate(seeds):
        extend(group, 0, seed)
    # The least-filled grain grows first, measured against its own target volume.
    waiting = [(float(totals[group] / targets[group]), group) for group in range(count) if fronts[group]]
    heapq.heapify(waiting)
    while waiting:
        _, group = heapq.heappop(waiting)
        front = fronts[group]
        while front:
            distance, cell = heapq.heappop(front)
            if assigned[cell] == -1:
                assigned[cell] = group
                totals[group] += volumes[cell]
                extend(group, distance, cell)
                if front:
                    heapq.heappush(waiting, (float(totals[group] / targets[group]), group))
                break
    if np.any(assigned == -1):
        raise ValueError(tr('В детали есть несвязные области без зерна. Используйте связную сетку.',
                            'A disconnected part received no seed. Use a connected mesh.'))
    _balance_to_targets(assigned, volumes, adjacency, targets, coarse_count, rng)
    return names[assigned], coarse_count

def _grow(seed: int, available: np.ndarray, target: float, centers, volumes, adjacency, rng) -> tuple[list[int], float]:
    front = [(0., seed)]
    visited = set()
    picked = []
    volume = 0.
    while front and volume < target:
        distance, cell = heapq.heappop(front)
        if cell in visited:
            continue
        visited.add(cell)
        larger = volume + volumes[cell]
        if picked and larger > target and larger - target > target - volume:
            break
        picked.append(cell)
        volume = larger
        for neighbor in adjacency[cell]:
            if available[neighbor] and neighbor not in visited:
                edge = float(np.linalg.norm(centers[neighbor] - centers[cell]))
                heapq.heappush(front, (distance + edge * rng.uniform(.72, 1.28), neighbor))
    return picked, volume


def _add(spec: AddGrains, groups: np.ndarray, centers, volumes, adjacency, rng) -> tuple[np.ndarray, list[str], float]:
    reference = float(volumes.sum())
    old_names = sorted(set(groups))
    fraction = spec.volume_fraction if spec.volume_fraction is not None else 0.5 / spec.count
    if fraction * spec.count >= 1:
        raise ValueError(tr('Новые зёрна должны оставить часть объёма прежним зёрнам.',
                            'The new grains must leave some volume for existing grains.'))
    names = _grain_names(spec.count, old_names)
    for _ in range(4):
        result = groups.copy()
        available = np.ones(len(groups), dtype=bool)
        for name in old_names:
            # Retain at least one cell of every existing region.
            available[int(rng.choice(np.flatnonzero(groups == name)))] = False
        seeds = []
        for name in names:
            if not np.any(available):
                break
            seed = _seed(available, centers, seeds, rng)
            cells, volume = _grow(seed, available, fraction * reference, centers, volumes, adjacency, rng)
            if abs(volume / reference - fraction) > spec.fraction_tolerance:
                break
            seeds.append(seed)
            available[cells] = False
            result[cells] = name
        if len(seeds) == spec.count:
            return result, names, fraction
    raise ValueError(tr('На этой сетке не удалось получить заданные доли связных зёрен. Уменьшите элементы или измените долю, допуск либо seed.',
                        'Could not grow connected grains at the requested fractions. Use a finer mesh or adjust the fraction, tolerance, or seed.'))


def _cut_mask(spec: SineCut, centers: np.ndarray, mesh: HexMesh) -> np.ndarray:
    if spec.axis == spec.along:
        raise ValueError(tr('Нормаль среза и направление синусоиды должны быть разными осями.',
                            'The cut normal and wave direction must be different axes.'))
    axis, along = 'xyz'.index(spec.axis), 'xyz'.index(spec.along)
    origin = spec.origin if spec.origin is not None else float(mesh.coordinates[:, along].min())
    limit = spec.at + spec.amplitude * np.sin(math.tau * (centers[:, along] - origin) / spec.wavelength + spec.phase_rad)
    difference = centers[:, axis] - limit
    kept = difference <= 0 if spec.keep == 'negative' else difference >= 0
    if np.all(kept) or not np.any(kept):
        raise ValueError(tr('Синусоидальный срез должен оставить и удалить хотя бы по одному элементу.',
                            'The sine cut must retain and remove at least one element each.'))
    return kept


def _write(destination: Path, mesh: HexMesh, groups: np.ndarray, kept: np.ndarray,
           faces: dict, cut_name: str | None) -> None:
    retained_nodes = np.unique(mesh.connectivity[kept].ravel())
    retained_faces = {key for key, owners in faces.items() if any(kept[index] for index, _ in owners)}
    included_faces = set()
    blocks = []
    for block in mesh.boundaries:
        if block.dimension == 2:
            mask = [tuple(sorted(row[:4])) in retained_faces for row in block.connectivity.tolist()]
        else:
            mask = np.isin(block.connectivity, retained_nodes).all(axis=1)
        cells = block.connectivity[mask]
        if len(cells):
            blocks.append(BoundaryBlock(block.dimension, block.names, block.kind, cells))
            if block.dimension == 2:
                included_faces.update(tuple(sorted(row[:4])) for row in cells.tolist())
    exposed, outer = [], []
    for key, owners in faces.items():
        remaining = [nodes for index, nodes in owners if kept[index]]
        if len(remaining) == 1:
            if len(owners) == 2:
                exposed.append(remaining[0])
            elif key not in included_faces:
                outer.append(remaining[0])
    if cut_name:
        if not exposed:
            raise ValueError(tr('Срез не образовал новой границы между элементами.',
                                'The cut did not expose a new interelement boundary.'))
        blocks.append(BoundaryBlock(2, (cut_name,), 3, np.asarray(exposed)))
    if outer:
        names = {name for block in blocks for name in block.names} | set(groups[kept])
        outer_name = 'outer'
        while outer_name in names:
            outer_name = '_' + outer_name
        blocks.append(BoundaryBlock(2, (outer_name,), 3, np.asarray(outer)))

    volume_groups = defaultdict(list)
    for index in np.flatnonzero(kept):
        volume_groups[groups[index]].append(index)
    with gmsh_model():
        by_name = defaultdict(list)
        first = True
        for name, indices in sorted(volume_groups.items()):
            entity = gmsh.model.addDiscreteEntity(3)
            if first:
                mask = np.isin(mesh.node_tags, retained_nodes)
                gmsh.model.mesh.addNodes(3, entity, mesh.node_tags[mask], mesh.coordinates[mask].ravel())
                first = False
            gmsh.model.mesh.addElementsByType(entity, 5, mesh.tags[indices], mesh.connectivity[indices].ravel())
            by_name[(3, name)].append(entity)
        next_tag = int(np.max(mesh.tags)) + 1
        for block in blocks:
            entity = gmsh.model.addDiscreteEntity(block.dimension)
            tags = np.arange(next_tag, next_tag + len(block.connectivity))
            next_tag += len(tags)
            gmsh.model.mesh.addElementsByType(entity, block.kind, tags, block.connectivity.ravel())
            for name in block.names:
                by_name[(block.dimension, name)].append(entity)
        # Place node records on the lowest-dimensional owning entities so other
        # readers can also recover physical point and boundary groups.
        gmsh.model.mesh.reclassifyNodes()
        for (dim, name), entities in by_name.items():
            gmsh.model.addPhysicalGroup(dim, entities, name=name)
        gmsh.option.setNumber('Mesh.Binary', 0)
        gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
        gmsh.option.setNumber('Mesh.SaveAll', 1)
        gmsh.write(str(destination))


def _include_grain(spec: InclusionShape, mesh: HexMesh, centers: np.ndarray, adjacency: list[list[int]]) -> np.ndarray:
    if spec.group in mesh.groups or any(spec.group in block.names for block in mesh.boundaries):
        raise ValueError(tr('Имя включения уже занято.', 'The inclusion group name is already in use.'))
    inside = np.linalg.norm(centers - spec.center, axis=1) <= spec.radius
    if not inside.any():
        raise ValueError(tr('Сфера не захватывает центры элементов. Измените центр или увеличьте радиус.',
                            'The sphere contains no element centers. Move the center or increase the radius.'))
    if set(mesh.groups[~inside]) != set(mesh.groups):
        raise ValueError(tr('Включение поглощает существующее зерно целиком. Измените центр или уменьшите радиус.',
                            'The inclusion swallows an entire existing grain. Move the center or reduce the radius.'))
    remaining = set(np.flatnonzero(inside).tolist())
    queue = [remaining.pop()]
    for cell in queue:
        for neighbor in adjacency[cell]:
            if neighbor in remaining:
                remaining.remove(neighbor)
                queue.append(neighbor)
    if remaining:
        raise ValueError(tr('Включение распадается на несвязные части. Измените центр или радиус.',
                            'The inclusion is disconnected. Adjust the center or radius.'))
    groups = mesh.groups.copy()
    groups[inside] = spec.group
    return groups


def _verify_hex_geometry(original: HexMesh, edited: HexMesh) -> None:
    old_order = np.argsort(original.node_tags)
    new_order = np.argsort(edited.node_tags)
    # Allow only the rounding incurred by Gmsh's ASCII coordinate output.
    coordinate_tolerance = 8 * np.finfo(float).eps
    if (not np.array_equal(original.node_tags[old_order], edited.node_tags[new_order])
            or not np.allclose(original.coordinates[old_order], edited.coordinates[new_order],
                               rtol=coordinate_tolerance, atol=0)
            or not np.array_equal(original.tags, edited.tags)
            or not np.array_equal(original.connectivity, edited.connectivity)):
        raise ValueError(tr('Разбиение изменило узлы или связность Hex8.',
                            'The grain repartition changed nodes or Hex8 connectivity.'))



def _verify_repartition(original: HexMesh, edited: HexMesh) -> None:
    """Check that reassigning grain labels preserved geometry and boundary groups."""
    _verify_hex_geometry(original, edited)

    def memberships(mesh: HexMesh) -> Counter:
        return Counter((block.dimension, name, block.kind, tuple(sorted(nodes)))
                       for block in mesh.boundaries for nodes in block.connectivity.tolist() for name in block.names)

    old = memberships(original)
    names = {(dimension, name) for dimension, name, _, _ in old}
    new = memberships(edited)
    if old != {key: count for key, count in new.items() if key[:2] in names}:
        raise ValueError(tr('Разбиение изменило состав исходных групп границы.',
                            'The grain repartition changed the membership of existing boundary groups.'))


def apply_grain_layout(source: Path, layout: Path, destination: Path) -> None:
    """Apply saved element labels to the shared mesh with its current surface groups."""
    mesh, saved = _read(source), _read(layout)
    _verify_hex_geometry(mesh, saved)
    faces, _ = _topology(mesh.connectivity)
    _write(destination, mesh, saved.groups, np.ones(len(mesh.tags), dtype=bool), faces, None)
    _verify_repartition(mesh, _read(destination))


def edit_hex_mesh(source: Path, destination: Path, operation: str, spec: MeshGrains | ConfiguredMeshGrains | SineCut | InclusionShape) -> dict:
    mesh = _read(source)
    centers, volumes = _centers_and_volumes(mesh)
    faces, adjacency = _topology(mesh.connectivity)
    groups = mesh.groups
    kept = np.ones(len(centers), dtype=bool)
    cut_name = None
    result = {'operation': operation, 'reference_volume': float(volumes.sum())}
    if operation == 'cut':
        if spec.group in set(groups) or any(spec.group in block.names for block in mesh.boundaries):
            raise ValueError(tr('Имя новой группы среза уже занято.', 'The new cut group name is already in use.'))
        kept = _cut_mask(spec, centers, mesh)
        cut_name = spec.group
        result.update(cut_group=cut_name, removed_elements=int((~kept).sum()), removed_volume=float(volumes[~kept].sum()))
    elif operation == 'inclusion':
        groups = _include_grain(spec, mesh, centers, adjacency)
        result['inclusion_group'] = spec.group
    else:
        if isinstance(spec, MeshGrains):
            _check_grain_count(spec.count, len(centers))
        rng = np.random.default_rng(spec.seed % (1 << 64))
        if isinstance(spec, ConfiguredMeshGrains):
            groups, coarse_count = _configured_partition(spec, centers, volumes, adjacency, rng)
            new = sorted(set(groups))
        elif operation in ('partition', 'repartition'):
            groups = _partition(spec, centers, adjacency, rng,
                                balance_volumes=volumes if operation == 'repartition' else None)
            new = sorted(set(groups))
            if operation == 'repartition' and len(new) != spec.count:
                raise ValueError(tr('Не удалось выделить все зёрна. Попробуйте другое начальное число генератора.',
                                    'Could not assign all grains. Try a different random seed.'))
        else:
            groups, new, fraction = _add(spec, groups, centers, volumes, adjacency, rng)
            result['target_volume_fraction'] = fraction
        angle_rng = np.random.default_rng((spec.seed + 139) % (1 << 64))
        result['new_orientations'] = {
            name: [float(angle_rng.uniform(0, math.tau)), math.acos(angle_rng.uniform(-1, 1)),
                   float(angle_rng.uniform(0, math.tau))] for name in new
        }
    _write(destination, mesh, groups, kept, faces, cut_name)
    if operation == 'repartition':
        _verify_repartition(mesh, _read(destination))
    retained_volume = float(volumes[kept].sum())
    result['volume'] = retained_volume
    result['grains'] = []
    names, labels, counts = np.unique(groups[kept], return_inverse=True, return_counts=True)
    totals = np.bincount(labels, weights=volumes[kept])
    result['grains'] = [{'group': name, 'elements': int(count), 'volume': float(volume),
                         'volume_fraction': float(volume / retained_volume)}
                        for name, count, volume in zip(names, counts, totals)]
    if isinstance(spec, ConfiguredMeshGrains):
        coarse_names = set(_grain_names(coarse_count, set()))
        coarse_volume = sum(volume for name, volume in zip(names, totals) if name in coarse_names)
        coarse_fraction = min(1., float(coarse_volume / retained_volume))
        if isinstance(spec.distribution, BimodalGrains) and coarse_fraction <= coarse_count / len(names) + 1e-12:
            raise ValueError(tr('На этой сетке мелкие и крупные зёрна получились одного размера. Уменьшите число зёрен или измельчите сетку.',
                                'The mesh could not distinguish the two grain sizes. Use fewer grains or refine the mesh.'))
        settings = spec.distribution.model_dump(mode='json')
        if settings.get('grain_count') is not None:
            settings.pop('mean_grain_fraction', None)
        result['microstructure'] = {
            'settings': settings,
            'largest_grain_fraction': min(1., float(totals.max() / retained_volume)),
            'large_grains': coarse_count,
            'large_volume_fraction': coarse_fraction,
        }
    return result
