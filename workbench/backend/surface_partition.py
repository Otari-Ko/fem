"""Split named surface groups by assigning existing facets to child groups."""

import math
from pathlib import Path

import gmsh
import numpy as np

from cad_recipe import SurfaceCircle, SurfaceCuts, SurfaceGrid, SurfaceLine, SurfacePartition
from locale_messages import tr
from mesh import gmsh_model

AXES = 'xyz'


def _bin_facets(pattern: SurfaceGrid | SurfaceCuts | SurfaceCircle | SurfaceLine, vertices, centers):
    lower = vertices.min(axis=(0, 1))
    upper = vertices.max(axis=(0, 1))
    span = upper - lower
    tolerance = float(span.max()) * 1e-10
    crossing = np.zeros(len(vertices), dtype=bool)

    def bins(axis, cuts):
        low = vertices[:, :, axis].min(axis=1)
        high = vertices[:, :, axis].max(axis=1)
        for cut in cuts:
            crossing[:] |= (low < cut - tolerance) & (high > cut + tolerance)
        return np.searchsorted(cuts, centers[:, axis], side='right')

    if isinstance(pattern, SurfaceCuts):
        axis = AXES.index(pattern.axis)
        cuts = pattern.positions
        if any(a >= b for a, b in zip(cuts, cuts[1:])) or not lower[axis] < cuts[0] <= cuts[-1] < upper[axis]:
            raise ValueError(tr('Координаты разрезов должны возрастать и лежать внутри диапазона грани.',
                                'Cut coordinates must increase and lie within the face extents.'))
        return bins(axis, cuts), len(cuts) + 1, crossing

    axes = [AXES.index(axis) for axis in pattern.axes] if pattern.axes else sorted(np.argsort(-span, kind='stable')[:2])
    if axes[0] == axes[1] or any(span[axis] <= tolerance for axis in axes):
        raise ValueError(tr('Выберите две разные оси, вдоль которых простирается поверхность.',
                            'Choose two different axes along which the surface extends.'))
    if isinstance(pattern, SurfaceGrid):
        total = math.prod(pattern.counts)
        if not 2 <= total <= 24:
            raise ValueError(tr('Прямоугольное разбиение должно дать от 2 до 24 частей.',
                                'The rectangular grid must produce 2 to 24 parts.'))
        parts = [bins(axis, np.linspace(lower[axis], upper[axis], count + 1)[1:-1])
                 for axis, count in zip(axes, pattern.counts)]
        return np.ravel_multi_index(parts, pattern.counts), total, crossing

    if isinstance(pattern, SurfaceCircle):
        delta = centers[:, axes] - pattern.center
        return (np.hypot(delta[:, 0], delta[:, 1]) > pattern.radius).astype(int), 2, None

    direction = np.subtract(pattern.end, pattern.start)
    length = math.hypot(*direction)
    if length <= tolerance or not math.isfinite(length):
        raise ValueError(tr('Задайте две разные точки прямой.', 'Choose two distinct points on the line.'))
    normal = np.array([-direction[1], direction[0]]) / length
    signed = (vertices[:, :, axes] - pattern.start) @ normal
    crossing = (signed.min(axis=1) < -tolerance) & (signed.max(axis=1) > tolerance)
    return (((centers[:, axes] - pattern.start) @ normal) >= 0).astype(int), 2, crossing


def partition_surface(source: Path, destination: Path, spec: SurfacePartition) -> dict:
    with gmsh_model(source):
        surface_groups = {tag: (gmsh.model.getPhysicalName(2, tag) or f'2:{tag}',
                                gmsh.model.getEntitiesForPhysicalGroup(2, tag).tolist())
                          for _, tag in gmsh.model.getPhysicalGroups(2)}
        matches = [entities for name, entities in surface_groups.values() if name == spec.group]
        if len(matches) != 1 or not gmsh.model.getEntities(3):
            raise ValueError(tr('Выберите одну именованную группу поверхностей объёмной сетки.',
                                'Choose one named surface group on a 3D mesh.'))
        entities = matches[0]
        tags, points, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)
        sorted_tags = tags[order]
        coordinates = points.reshape(-1, 3)[order]
        blocks = []
        all_centers = []
        all_vertices = []
        for entity in entities:
            kinds, elements, nodes = gmsh.model.mesh.getElements(2, entity)
            for kind, ids, sequence in zip(kinds, elements, nodes):
                _, _, _, count, _, corners = gmsh.model.mesh.getElementProperties(int(kind))
                if corners not in (3, 4):
                    raise ValueError(tr('Поддерживаются треугольные и четырёхугольные грани.',
                                        'Use triangular or quadrilateral facets.'))
                connectivity = sequence.reshape(-1, count)
                vertices = coordinates[np.searchsorted(sorted_tags, connectivity[:, :corners])]
                blocks.append((entity, int(kind), ids, connectivity, len(vertices)))
                # Pad triangles to concatenate them with quadrilaterals. Their
                # centers and areas below still use the three original corners.
                all_vertices.append(vertices if corners == 4 else vertices[:, [0, 1, 2, 2]])
                all_centers.append(vertices.mean(axis=1))
        if not blocks:
            raise ValueError(tr('В исходной группе нет граней сетки.', 'The source group has no mesh facets.'))

        vertices = np.concatenate(all_vertices)
        centers = np.concatenate(all_centers)
        parts, count, crossing = _bin_facets(spec.pattern, vertices, centers)
        counts = np.bincount(parts, minlength=count)
        if (counts == 0).any():
            raise ValueError(tr('Хотя бы одна часть пуста. Проверьте координаты разреза или используйте более мелкую сетку.',
                                'At least one part is empty. Check the cut coordinates or use a finer mesh.'))
        names = [name.strip() for name in spec.names] if spec.names is not None else [
            f'{spec.group[:92]}_{index + 1}' for index in range(count)]
        occupied = {gmsh.model.getPhysicalName(dim, tag) for dim, tag in gmsh.model.getPhysicalGroups()}
        if len(names) != count or len(set(names)) != count or not all(names) or occupied.intersection(names):
            raise ValueError(tr('Укажите уникальные новые имена для всех частей.',
                                'Enter a unique unused name for every part.'))

        children = [[] for _ in names]
        replacements = {entity: [] for entity in entities}
        offset = 0
        for entity, kind, ids, connectivity, size in blocks:
            labels = parts[offset:offset + size]
            offset += size
            gmsh.model.mesh.removeElements(2, entity, ids)
            for part in np.unique(labels):
                mask = labels == part
                fragment = gmsh.model.addDiscreteEntity(2)
                gmsh.model.mesh.addElementsByType(fragment, kind, ids[mask], connectivity[mask].ravel())
                children[part].append(fragment)
                replacements[entity].append(fragment)

        # All existing group memberships survive, including a group overlapping
        # the source surface or a condition referring to the original name.
        for tag, (name, members) in surface_groups.items():
            additions = [fragment for member in members for fragment in replacements.get(member, ())]
            if additions:
                gmsh.model.removePhysicalGroups([(2, tag)])
                gmsh.model.addPhysicalGroup(2, members + additions, tag, name)
        for name, fragments in zip(names, children):
            gmsh.model.addPhysicalGroup(2, fragments, name=name)
        gmsh.option.setNumber('Mesh.Binary', 0)
        gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
        gmsh.option.setNumber('Mesh.SaveAll', 1)
        gmsh.write(str(destination))

    edge = vertices[:, 2] - vertices[:, 0]
    areas = 0.5 * (np.linalg.norm(np.cross(vertices[:, 1] - vertices[:, 0], edge), axis=1)
                   + np.linalg.norm(np.cross(edge, vertices[:, 3] - vertices[:, 0]), axis=1))
    return {'group': spec.group, 'parts': [
        {'name': name, 'facets': int(counts[index]), 'area': float(areas[parts == index].sum())}
        for index, name in enumerate(names)],
        'crossing_facets': int(crossing.sum()) if crossing is not None else None}
