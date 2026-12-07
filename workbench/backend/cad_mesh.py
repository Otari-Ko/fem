"""Evaluate a declarative OpenCASCADE recipe and mesh the resulting solid."""

from contextlib import contextmanager
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import gmsh
import numpy as np

from cad_grains import split_solid
from cad_recipe import Box, CadMeshOptions, CadRecipe, CadRefinement, Cut, Cylinder, Extrude, Fuse, PlaneGroup, Sphere, SphereGroup
from freecad_import import export_freecad_solid
from locale_messages import tr
from mesh import describe_mesh, gmsh_model
from mesh_generation import MAX_INTERACTIVE_CELLS, mesh_hex8, validate_mesh_size


def _single_volume(result, step: str) -> int:
    volumes = [tag for dim, tag in result if dim == 3]
    if len(volumes) != 1:
        raise ValueError(tr(f'Операция {step} должна дать одно связное тело.',
                            f'Operation {step} must result in one connected solid.'))
    return volumes[0]


def _extrude(step: Extrude) -> int:
    points = np.asarray(step.points)
    if len(set(map(tuple, points))) != len(points):
        raise ValueError(tr(f'{step.id}: точки контура должны быть различны.',
                            f'{step.id}: profile vertices must be distinct.'))
    relative = points - points[0]
    _, singular, directions = np.linalg.svd(relative, full_matrices=False)
    normal = directions[-1]
    tolerance = singular[0] * 1e-9
    if singular[1] <= tolerance or singular[2] > tolerance or abs(normal @ step.vector) <= tolerance:
        raise ValueError(tr(f'{step.id}: нужен плоский контур и вытягивание из его плоскости.',
                            f'{step.id}: use a planar profile and extrude out of its plane.'))
    occ = gmsh.model.occ
    vertices = [occ.addPoint(*point) for point in points]
    lines = [occ.addLine(a, b) for a, b in zip(vertices, vertices[1:] + vertices[:1])]
    surface = occ.addPlaneSurface([occ.addCurveLoop(lines)])
    return _single_volume(occ.extrude([(2, surface)], *step.vector), step.id)


def _build_solid(recipe: CadRecipe) -> int:
    occ = gmsh.model.occ
    bodies = {}
    used = set()

    def consume(names, operation):
        if len(set(names)) != len(names) or any(name not in bodies for name in names):
            raise ValueError(tr(f'Операция {operation} ссылается на отсутствующее или повторное тело.',
                                f'Operation {operation} references an unavailable or repeated body.'))
        return [(3, bodies.pop(name)) for name in names]

    for step in recipe.steps:
        if step.id in used:
            raise ValueError(tr(f'Имя CAD-операции уже занято: {step.id}.', f'CAD operation name already used: {step.id}.'))
        used.add(step.id)
        if isinstance(step, Box):
            tag = occ.addBox(*step.origin, *step.size)
        elif isinstance(step, Cylinder):
            if not any(step.vector):
                raise ValueError(tr(f'{step.id}: вектор цилиндра должен быть ненулевым.',
                                    f'{step.id}: cylinder vector must be nonzero.'))
            tag = occ.addCylinder(*step.origin, *step.vector, step.radius)
        elif isinstance(step, Sphere):
            tag = occ.addSphere(*step.center, step.radius)
        elif isinstance(step, Extrude):
            tag = _extrude(step)
        elif isinstance(step, Fuse):
            first, *rest = consume(step.bodies, step.id)
            result, _ = occ.fuse([first], rest)
            tag = _single_volume(result, step.id)
        elif isinstance(step, Cut):
            body, *tools = consume([step.body, *step.tools], step.id)
            tag = body[1]
            for name, tool in zip(step.tools, tools):
                before = occ.getMass(3, tag)
                result, _ = occ.cut([(3, tag)], [tool])
                tag = _single_volume(result, step.id)
                after = occ.getMass(3, tag)
                if after >= before or math.isclose(before, after, rel_tol=1e-12):
                    raise ValueError(tr(f'{step.id}: инструмент {name} не вырезал объём.',
                                        f'{step.id}: cutter {name} did not remove volume.'))
        volume = occ.getMass(3, tag)
        if not math.isfinite(volume) or volume <= 0:
            raise ValueError(tr(f'{step.id}: получено вырожденное тело.', f'{step.id}: degenerate solid.'))
        bodies[step.id] = tag
    if len(bodies) != 1:
        raise ValueError(tr('Рецепт должен оставить ровно одно тело. Объедините части детали и используйте инструменты вырезания.',
                            'The recipe must leave one solid. Fuse the part components and use each cutter.'))
    occ.synchronize()
    return next(iter(bodies.values()))


def _flat_on_axis(bounds, axis, coordinate, tolerance):
    return max(abs(bounds[axis] - coordinate), abs(bounds[axis + 3] - coordinate)) <= tolerance


def _surface_samples(tag: int) -> np.ndarray:
    lower, upper = gmsh.model.getParametrizationBounds(2, tag)
    fractions = (0.13, 0.43, 0.78)
    parameters = [value for u in fractions for v in fractions
                  for value in (lower[0] + u * (upper[0] - lower[0]), lower[1] + v * (upper[1] - lower[1]))]
    return np.asarray(gmsh.model.getValue(2, tag, parameters)).reshape(-1, 3)


def _matches_cylinder(tag, bounds, selector, axis, tolerance):
    if gmsh.model.getType(2, tag) != 'Cylinder':
        return False
    if selector.span:
        low, high = selector.span
        if low >= high:
            raise ValueError(tr('Границы интервала цилиндра должны идти по возрастанию.',
                                'Cylinder span must be an increasing interval.'))
        if bounds[axis] < low - tolerance or bounds[axis + 3] > high + tolerance:
            return False
    points = _surface_samples(tag)
    radial = np.delete(points, axis, axis=1) - selector.center
    return bool(np.all(np.abs(np.linalg.norm(radial, axis=1) - selector.radius) <= tolerance))


def _mark_boundaries(body: int, bounds, selectors) -> dict[str, list[int]]:
    tolerance = max(3e-7, max(bounds[i + 3] - bounds[i] for i in range(3)) * 1e-8)
    faces = {tag: gmsh.model.getBoundingBox(2, tag)
             for dim, tag in gmsh.model.getBoundary([(3, body)], oriented=False) if dim == 2}
    groups = {}
    assigned = set()
    for selector in selectors:
        if selector.name in groups:
            raise ValueError(tr(f'Имя группы повторяется: {selector.name}.', f'Duplicate group name: {selector.name}.'))
        if isinstance(selector, PlaneGroup):
            axis = 'xyz'.index(selector.axis)
            selected = [tag for tag, box in faces.items() if _flat_on_axis(box, axis, selector.at, tolerance)]
        elif isinstance(selector, SphereGroup):
            selected = [tag for tag in faces if gmsh.model.getType(2, tag) == 'Sphere' and np.all(
                np.abs(np.linalg.norm(_surface_samples(tag) - selector.center, axis=1) - selector.radius) <= tolerance
            )]
        else:
            axis = 'xyz'.index(selector.axis)
            selected = [tag for tag, box in faces.items() if _matches_cylinder(tag, box, selector, axis, tolerance)]
        if not selected:
            raise ValueError(tr(f'Группа {selector.name} не совпала ни с одной поверхностью тела.',
                                f'Group {selector.name} matched no surface of the solid.'))
        groups[selector.name] = selected
        assigned.update(selected)

    explicit_names = set(groups)
    for tag in sorted(faces.keys() - assigned):
        name = f'face_{tag}'
        for axis in range(3):
            for offset, side in ((0, 'min'), (3, 'max')):
                candidate = 'xyz'[axis] + side
                if candidate not in explicit_names and _flat_on_axis(
                        faces[tag], axis, bounds[axis + offset], tolerance):
                    name = candidate
        if name == f'face_{tag}' and name in groups:
            name = f'outer_face_{tag}'
            while name in groups:
                name = '_' + name
        groups.setdefault(name, []).append(tag)

    return groups


def _apply_refinements(mesh_size: float, groups: dict[str, list[int]], refinements: list[CadRefinement]) -> bool:
    fields = gmsh.model.mesh.field
    sizes = []
    for refinement in refinements:
        names = refinement.groups or list(groups)
        unknown = set(names) - groups.keys()
        if unknown:
            missing = ', '.join(sorted(unknown))
            raise ValueError(tr(f'Не найдены группы граней: {missing}.', f'Unknown surface groups: {missing}.'))
        if refinement.size >= mesh_size:
            continue
        surfaces = sorted({tag for name in names for tag in groups[name]})
        area = sum(gmsh.model.occ.getMass(2, tag) for tag in surfaces)
        estimate = (area / refinement.size / refinement.size) * max(1, refinement.distance / refinement.size)
        if estimate > MAX_INTERACTIVE_CELLS:
            raise ValueError(tr('Для сгущения выберите крупнее размер, меньшую зону перехода или меньше граней.',
                                'Use a larger size, shorter transition distance, or fewer faces for refinement.'))
        distance = fields.add('Distance')
        fields.setNumbers(distance, 'SurfacesList', surfaces)
        fields.setNumber(distance, 'Sampling', 45)
        size = fields.add('Threshold')
        fields.setNumber(size, 'InField', distance)
        fields.setNumber(size, 'SizeMin', refinement.size)
        fields.setNumber(size, 'SizeMax', mesh_size)
        fields.setNumber(size, 'DistMin', 0)
        fields.setNumber(size, 'DistMax', refinement.distance)
        sizes.append(size)
    if not sizes:
        return False
    background = fields.add('Min')
    fields.setNumbers(background, 'FieldsList', sizes)
    fields.setAsBackgroundMesh(background)
    gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
    return True


def _named_boundaries(body: int, bounds, options: CadMeshOptions) -> dict[str, list[int]]:
    groups = _mark_boundaries(body, bounds, options.groups)
    if set(options.boundary_names) - groups.keys():
        raise ValueError(tr('Переименованная группа отсутствует в геометрии.', 'A renamed surface group is missing from the geometry.'))
    named_groups = {options.boundary_names.get(name, name): tags for name, tags in groups.items()}
    if len(named_groups) != len(groups):
        raise ValueError(tr('Имена групп граней должны быть уникальны.', 'Surface group names must be unique.'))
    return named_groups


def _mesh_solid(destination: Path, body: int, options: CadMeshOptions) -> tuple[float, float, dict]:
    bounds = gmsh.model.getBoundingBox(3, body)
    mesh_size = validate_mesh_size([bounds[i + 3] - bounds[i] for i in range(3)], options.mesh_size)
    named_groups = _named_boundaries(body, bounds, options)
    split = options.grain_split
    volumes = [body]
    volume_names = ['body']
    if split is not None:
        volume_names = ['grain_negative', 'grain_positive']
        if set(volume_names) & named_groups.keys():
            raise ValueError(tr('Имя зерна совпадает с именем внешней группы.',
                                'A grain name conflicts with an exterior group.'))
        volumes, interface, named_groups, at = split_solid(body, bounds, named_groups, split)
    for name, tags in named_groups.items():
        gmsh.model.addPhysicalGroup(2, tags, name=name)
    for name, volume in zip(volume_names, volumes):
        gmsh.model.addPhysicalGroup(3, [volume], name=name)
    local_sizes = _apply_refinements(mesh_size, named_groups, options.refinements)
    if any(gmsh.model.getType(2, face) == 'Sphere' for faces in named_groups.values() for face in faces):
        # A pore wall needs enough surface cells before tetrahedra are subdivided into Hex8.
        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 10)
    quality = mesh_hex8(destination, mesh_size, volumes, retry_refinement=local_sizes)
    occ = gmsh.model.occ
    details = {name: {'surfaces': len(tags), 'area': sum(occ.getMass(2, tag) for tag in tags)}
               for name, tags in named_groups.items()}
    summary = {'cad_volume': sum(occ.getMass(3, tag) for tag in volumes), 'bounds': list(bounds), 'boundary_details': details,
               'refinements': [rule.model_dump(mode='json') for rule in options.refinements]}
    if local_sizes:
        summary['refinement_boundary_size_extension'] = bool(gmsh.option.getNumber('Mesh.MeshSizeExtendFromBoundary'))
        summary['refinement_surface_algorithm'] = int(gmsh.option.getNumber('Mesh.Algorithm'))
    inactive = [rule.model_dump(mode='json') for rule in options.refinements if rule.size >= mesh_size]
    if inactive:
        summary['inactive_refinements'] = inactive
    if split is not None:
        mesh_blocks = [gmsh.model.mesh.getElementsByType(5, volume) for volume in volumes]
        shared = set(np.intersect1d(mesh_blocks[0][1], mesh_blocks[1][1]))
        interface_nodes = {node for face in interface for node in gmsh.model.mesh.getNodes(2, face, includeBoundary=True)[0]}
        if not shared or shared != interface_nodes:
            raise ValueError(tr('Сетка зёрен должна иметь общие узлы по всей границе.',
                                'The grain meshes must share nodes over their entire interface.'))
        summary['grain_split'] = {**split.model_dump(mode='json'), 'at': at}
        summary['grains'] = [{'group': name, 'side': side, 'elements': len(block[0])}
                             for name, side, block in zip(volume_names, ('negative', 'positive'), mesh_blocks)]
        summary['shared_interface_nodes'] = len(shared)
    gmsh.write(str(destination.with_name('geometry.brep')))
    return quality, mesh_size, summary


def generate_cad(destination: Path, recipe: CadRecipe) -> tuple[dict, float, float, dict]:
    with gmsh_model():
        stats = _mesh_solid(destination, _build_solid(recipe), recipe)
    return describe_mesh(destination), *stats


@contextmanager
def _imported_model(source: Path):
    native = source.suffix == '.fcstd'
    with TemporaryDirectory(prefix='fem-cad-') as scratch:
        geometry = Path(scratch) / 'freecad.brep' if native else source
        if native:
            export_freecad_solid(source, geometry)
        with gmsh_model():
            occ = gmsh.model.occ
            gmsh.option.setString('Geometry.OCCTargetUnit', 'MM')
            try:
                occ.importShapes(str(geometry), format='brep' if native else 'step')
                occ.synchronize()
            except Exception as error:
                raise ValueError(tr('Не удалось прочитать геометрию CAD.',
                                    'Could not read the CAD geometry.') + f' {error}') from error
            volumes = gmsh.model.getEntities(3)
            if len(volumes) != 1:
                raise ValueError(tr('В файле CAD должно быть ровно одно твёрдое тело.',
                                    'The CAD file must contain exactly one solid.'))
            _, body = volumes[0]
            mass = occ.getMass(3, body)
            if not math.isfinite(mass) or mass <= 0:
                raise ValueError(tr('У твёрдого тела должен быть положительный объём.',
                                    'The solid must have a positive volume.'))
            yield body


def mesh_imported_cad(source: Path, destination: Path, options: CadMeshOptions) -> tuple[dict, float, float, dict]:
    with _imported_model(source) as body:
        stats = _mesh_solid(destination, body, options)
    return describe_mesh(destination), *stats


def cad_surface_memberships(current: CadMeshOptions, previous: CadMeshOptions, source: Path | None) -> tuple[dict, dict]:
    """Resolve two sets of labels against the same, unmeshed CAD solid."""
    def memberships(body, options):
        groups = _named_boundaries(body, gmsh.model.getBoundingBox(3, body), options)
        return {name: frozenset(tags) for name, tags in groups.items()}

    if source is not None:
        with _imported_model(source) as body:
            return memberships(body, current), memberships(body, previous)
    with gmsh_model():
        body = _build_solid(current)
        return memberships(body, current), memberships(body, previous)
