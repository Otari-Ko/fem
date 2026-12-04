"""Generate three-dimensional meshes with named regions for the FEM reader."""

import csv
from itertools import combinations
import math
from pathlib import Path
import random

import gmsh
import numpy as np

from locale_messages import tr
from mesh import describe_mesh, gmsh_model


def _solid_geometry(shape, dimensions, radius, inner_radius):
    length, width, height = dimensions
    occ = gmsh.model.occ
    if shape in ('box', 'plate_with_hole'):
        body = occ.addBox(0, 0, 0, length, width, height)
        if shape == 'plate_with_hole':
            hole = occ.addCylinder(length / 2, width / 2, 0, 0, 0, height, radius)
            body = occ.cut([(3, body)], [(3, hole)])[0][0][1]
    else:
        body = occ.addCylinder(0, 0, 0, 0, 0, height, radius)
        if shape == 'tube':
            bore = occ.addCylinder(0, 0, 0, 0, 0, height, inner_radius)
            body = occ.cut([(3, body)], [(3, bore)])[0][0][1]
    occ.synchronize()
    return [body]


def _voronoi_geometry(dimensions, grains, rng):
    # Work in scaled coordinates so geometric predicates use one tolerance.
    scale = max(dimensions)
    bounds = np.array(dimensions) / scale
    sites = np.array([[rng.uniform(0.05, 0.95) * edge for edge in bounds] for _ in range(grains)])
    box_normals = np.vstack((-np.eye(3), np.eye(3)))
    box_offsets = np.r_[np.zeros(3), bounds]
    triples = np.array(list(combinations(range(grains + 5), 3)))
    vertices, edges, faces, volumes = [], {}, {}, []
    geo = gmsh.model.geo

    for index, site in enumerate(sites):
        neighbors = np.delete(sites, index, axis=0)
        delta = neighbors - site
        normals = delta / np.linalg.norm(delta, axis=1)[:, None]
        normals = np.vstack((box_normals, normals))
        offsets = np.r_[box_offsets, np.einsum('ij,ij->i', normals[6:], (neighbors + site) / 2)]

        # A convex cell vertex is an intersection of three of its bounding planes.
        matrices = normals[triples]
        independent = np.abs(np.linalg.det(matrices)) > 1e-10
        vertices_all = np.linalg.solve(matrices[independent], offsets[triples[independent], None])[:, :, 0]
        distances = vertices_all @ normals.T - offsets
        inside = np.all(distances <= 1e-9, axis=1)
        cell_points, distances = vertices_all[inside], distances[inside]

        point_ids = []
        for point in cell_points:
            for existing, tag in vertices:
                if np.max(np.abs(existing - point)) < 1e-8:
                    point_ids.append(tag)
                    break
            else:
                tag = geo.addPoint(*(point * scale))
                vertices.append((point, tag))
                point_ids.append(tag)

        shell = []
        for normal, signed_distances in zip(normals, distances.T):
            on_plane = np.flatnonzero(np.abs(signed_distances) <= 1e-9)
            polygon = {point_ids[i]: cell_points[i] for i in on_plane}
            if len(polygon) < 3:
                continue
            key = tuple(sorted(polygon))
            if key in faces:
                # The shared face has opposite outward normals in its two grains.
                shell.append(-faces[key])
                continue
            points = np.array(list(polygon.values()))
            relative = points - points.mean(axis=0)
            tangent = relative[np.argmax(np.linalg.norm(relative, axis=1))]
            bitangent = np.cross(normal, tangent)
            order = np.argsort(np.arctan2(relative @ bitangent, relative @ tangent))
            loop = [list(polygon)[i] for i in order]
            lines = []
            for start, end in zip(loop, loop[1:] + loop[:1]):
                low, high = sorted((start, end))
                if (low, high) not in edges:
                    edges[low, high] = geo.addLine(low, high)
                lines.append(edges[low, high] if start == low else -edges[low, high])
            face = geo.addPlaneSurface([geo.addCurveLoop(lines)])
            faces[key] = face
            shell.append(face)
        volumes.append(geo.addVolume([geo.addSurfaceLoop(shell)]))
    geo.synchronize()
    return volumes


def _label_boundaries(shape, dimensions, radius, inner_radius):
    groups = {}
    tolerance = max(2e-7, 1e-8 * max(dimensions))
    for _, surface in gmsh.model.getEntities(2):
        adjacent, _ = gmsh.model.getAdjacencies(2, surface)
        if len(adjacent) != 1:
            continue
        box = gmsh.model.getBoundingBox(2, surface)
        planar = [(axis, side) for axis, extent in enumerate(dimensions)
                  for side, coordinate in (('min', 0), ('max', extent))
                  if max(abs(box[axis] - coordinate), abs(box[axis + 3] - coordinate)) <= tolerance]
        if planar:
            axis, side = planar[0]
            name = 'xyz'[axis] + side
        elif shape in ('cylinder', 'tube'):
            name = 'outer_wall'
            if shape == 'tube' and max(abs(box[i]) for i in (0, 1, 3, 4)) < (radius + inner_radius) / 2:
                name = 'inner_wall'
        elif shape == 'plate_with_hole':
            name = 'hole_wall'
        else:
            raise RuntimeError(tr('Не удалось определить внешнюю грань сетки.',
                                  'Could not identify an outer mesh face.'))
        groups.setdefault(name, []).append(surface)
    for name, surfaces in groups.items():
        gmsh.model.addPhysicalGroup(2, surfaces, name=name)


MAX_INTERACTIVE_CELLS = 8000


def validate_mesh_size(dimensions, mesh_size):
    if mesh_size is None:
        mesh_size = max(dimensions) / 5
    if type(mesh_size) not in (int, float) or not math.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError(tr('Размер элемента должен быть положительным.', 'The mesh size must be positive.'))
    if math.prod(max(1, edge / mesh_size) for edge in dimensions) > MAX_INTERACTIVE_CELLS:
        raise ValueError(tr('Для интерактивного построения укажите более крупный размер элемента.',
                            'Choose a larger element size for interactive meshing.'))
    return mesh_size


def mesh_hex8(destination: Path, mesh_size: float, volumes: list[int], *, retry_refinement: bool = False) -> float:
    gmsh.option.setNumber('Mesh.MeshSizeMax', mesh_size)
    gmsh.option.setNumber('Mesh.ElementOrder', 1)
    gmsh.option.setNumber('Mesh.SubdivisionAlgorithm', 2)
    gmsh.option.setNumber('Mesh.MshFileVersion', 4.1)
    gmsh.option.setNumber('Mesh.Binary', 0)
    gmsh.option.setNumber('Mesh.SaveAll', 0)
    surface_algorithm = int(gmsh.option.getNumber('Mesh.Algorithm'))
    attempts = [(surface_algorithm, False)]
    if retry_refinement:
        # Alternate surface triangulations keep the same CAD and size fields.
        attempts.extend([(surface_algorithm, True), (5, True), (5, False)])
    for index, (algorithm, extend_boundary_sizes) in enumerate(attempts):
        if index:
            gmsh.model.mesh.clear()
            gmsh.option.setNumber('Mesh.Algorithm', algorithm)
            gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', int(extend_boundary_sizes))
        gmsh.model.mesh.generate(3)
        kinds, tags, _ = gmsh.model.mesh.getElements(3)
        if list(kinds) != [5] or any(not len(gmsh.model.mesh.getElementsByType(5, tag)[0]) for tag in volumes):
            raise RuntimeError(tr('Gmsh не построил Hex8 во всех объёмах.', 'Gmsh did not produce Hex8 in every volume.'))
        quality = float(np.min(gmsh.model.mesh.getElementQualities(tags[0], 'minSJ')))
        if not math.isfinite(quality) or quality <= 0:
            continue
        determinant = float(np.min(gmsh.model.mesh.getElementQualities(tags[0], 'minDetJac')))
        if not math.isfinite(determinant) or determinant <= 0:
            continue
        gmsh.write(str(destination))
        return quality
    if retry_refinement:
        raise RuntimeError(tr('Варианты триангуляции и перехода размеров дали вырожденные или перевёрнутые Hex8. Увеличьте зону перехода или локальный размер.',
                              'Alternate surface triangulations and size transitions produced degenerate or inverted Hex8. Increase the transition distance or local size.'))
    raise RuntimeError(tr('Найдены вырожденные или перевёрнутые Hex8. Попробуйте меньший размер элемента или другой seed.',
                          'Degenerate or inverted Hex8 found. Try a smaller mesh size or a different seed.'))


def generate_part(destination: Path, recipe: dict) -> tuple[dict, list[str], float, float]:
    shape = recipe['shape']
    if shape not in ('box', 'cylinder', 'tube', 'plate_with_hole', 'polycrystal'):
        raise ValueError(tr('Неизвестный тип геометрии.', 'Unknown geometry type.'))
    length, width, height = (recipe.get(axis) for axis in ('length', 'width', 'height'))
    radius, inner_radius = (recipe.get(key) for key in ('radius', 'inner_radius'))
    if shape in ('cylinder', 'tube'):
        if type(radius) not in (int, float) or not math.isfinite(radius) or radius <= 0:
            raise ValueError(tr('Укажите положительный внешний радиус.', 'Specify a positive outer radius.'))
        length = width = 2 * radius
    dimensions = (length, width, height)
    if any(type(edge) not in (int, float) or not math.isfinite(edge) or edge <= 0 for edge in dimensions):
        raise ValueError(tr('Укажите положительные размеры детали.', 'Specify positive part dimensions.'))
    if shape == 'plate_with_hole' and (type(radius) not in (int, float) or not 0 < 2 * radius < min(length, width)):
        raise ValueError(tr('Диаметр отверстия должен быть меньше длины и ширины пластины.',
                            'The hole diameter must be smaller than the plate length and width.'))
    if shape == 'tube' and (type(inner_radius) not in (int, float) or not 0 < inner_radius < radius):
        raise ValueError(tr('Внутренний радиус должен быть между нулём и внешним радиусом.',
                            'The inner radius must be between zero and the outer radius.'))
    mesh_size = validate_mesh_size(dimensions, recipe.get('mesh_size'))
    grains = recipe.get('grains', 1)
    seed = recipe.get('seed', 17)
    if shape == 'polycrystal' and (type(grains) is not int or not 2 <= grains <= 32 or type(seed) is not int):
        raise ValueError(tr('Укажите от 2 до 32 зёрен и целочисленный seed.', 'Use 2 to 32 grains and an integer seed.'))

    rng = random.Random(seed)
    with gmsh_model():
        if shape == 'polycrystal':
            volumes = _voronoi_geometry(dimensions, grains, rng)
            names = [f'grain_{index:04d}' for index in range(1, grains + 1)]
        else:
            volumes = _solid_geometry(shape, dimensions, radius, inner_radius)
            names = ['body']
        for volume, name in zip(volumes, names):
            gmsh.model.addPhysicalGroup(3, [volume], name=name)
        _label_boundaries(shape, dimensions, radius, inner_radius)
        quality = mesh_hex8(destination, mesh_size, volumes)

    if shape == 'polycrystal':
        with destination.with_name('orientations.csv').open('w', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(('group', 'phi1', 'Phi', 'phi2'))
            for name in names:
                writer.writerow((name, math.tau * rng.random(), math.acos(2 * rng.random() - 1), math.tau * rng.random()))
    return describe_mesh(destination), names, quality, mesh_size
