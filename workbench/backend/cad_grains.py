"""Split an OpenCASCADE solid with a plane while retaining its exterior groups."""

from itertools import product
import math

import gmsh
import numpy as np

from cad_recipe import CadGrainSplit
from locale_messages import tr


def _cutting_plane(bounds, axis: int, at: float, padding: float) -> int:
    other = [i for i in range(3) if i != axis]
    points = []
    for a, b in ((0, 0), (3, 0), (3, 3), (0, 3)):
        xyz = [at, at, at]
        xyz[other[0]] = bounds[other[0] + a] + (padding if a else -padding)
        xyz[other[1]] = bounds[other[1] + b] + (padding if b else -padding)
        points.append(gmsh.model.occ.addPoint(*xyz))
    edges = [gmsh.model.occ.addLine(a, b) for a, b in zip(points, points[1:] + points[:1])]
    return gmsh.model.occ.addPlaneSurface([gmsh.model.occ.addCurveLoop(edges)])


def _exterior_mapping(source_faces: set[int], exterior: set[int], tolerance: float) -> dict[int, list[int]]:
    occ = gmsh.model.occ
    bounds = {tag: occ.getBoundingBox(2, tag) for tag in source_faces}
    descendants: dict[int, list[int]] = {tag: [] for tag in source_faces}
    # OCC can retain tags for unchanged faces. Split faces need their trimmed
    # surface matched to the original, which is still available in the model.
    for face in sorted(exterior):
        if face in source_faces:
            descendants[face].append(face)
            continue
        box = occ.getBoundingBox(2, face)
        candidates = [tag for tag, ref in bounds.items() if all(
            box[i] >= ref[i] - tolerance and box[i + 3] <= ref[i + 3] + tolerance for i in range(3)
        )]
        low, high = gmsh.model.getParametrizationBounds(2, face)
        parameters = [low + (high - low) * [u, v] for u, v in product(np.linspace(0.08, 0.92, 9), repeat=2)]
        inside = [uv for uv in parameters if gmsh.model.isInside(2, face, uv, parametric=True)]
        if not inside:
            raise ValueError(tr('Не удалось сопоставить фрагмент внешней грани с исходной гранью.',
                                'Could not map an exterior fragment to its original face.'))
        xyz = gmsh.model.getValue(2, face, np.asarray(inside).ravel())
        matches = []
        for candidate in candidates:
            nearest, _ = gmsh.model.getClosestPoint(2, candidate, xyz)
            if (np.max(np.abs(nearest - xyz)) <= tolerance
                    and gmsh.model.isInside(2, candidate, nearest) == len(inside)):
                matches.append(candidate)
        if len(matches) != 1:
            raise ValueError(tr('Привязка новой внешней грани к исходной группе неоднозначна.',
                                'A new exterior face has an ambiguous original group.'))
        descendants[matches[0]].append(face)
    for face, fragments in descendants.items():
        area = occ.getMass(2, face)
        actual = sum(occ.getMass(2, tag) for tag in fragments)
        if not fragments or not math.isclose(actual, area, rel_tol=1e-7, abs_tol=1e-10):
            raise ValueError(tr('При разрезе не удалось сохранить площадь одной из внешних граней.',
                                'The cut did not preserve the area of an exterior face.'))
    return descendants


def split_solid(body: int, bounds, groups: dict[str, list[int]], request: CadGrainSplit
                ) -> tuple[list[int], set[int], dict[str, list[int]], float]:
    occ = gmsh.model.occ
    axis = 'xyz'.index(request.axis)
    at = request.at if request.at is not None else (bounds[axis] + bounds[axis + 3]) / 2
    span = max(bounds[i + 3] - bounds[i] for i in range(3))
    tolerance = max(3e-7, 2e-6 * span)
    if not bounds[axis] + tolerance < at < bounds[axis + 3] - tolerance:
        raise ValueError(tr('Плоскость разреза должна проходить внутри детали.',
                            'The cutting plane must pass through the interior of the part.'))
    plane = _cutting_plane(bounds, axis, at, span)
    original_volume = occ.getMass(3, body)
    _, mapping = occ.fragment([(3, body)], [(2, plane)], removeObject=False)
    occ.synchronize()
    volumes = sorted({tag for dim, tag in mapping[0] if dim == 3},
                     key=lambda tag: occ.getCenterOfMass(3, tag)[axis])
    if len(volumes) != 2 or body in volumes:
        raise ValueError(tr('Разрез должен дать два связных объёма по разные стороны плоскости.',
                            'The cut must produce two connected volumes on opposite sides of the plane.'))
    lower, upper = [occ.getBoundingBox(3, volume) for volume in volumes]
    boundaries = [{tag for dim, tag in gmsh.model.getBoundary([(3, volume)], oriented=False) if dim == 2}
                  for volume in volumes]
    interface = boundaries[0] & boundaries[1]
    actual_volume = sum(occ.getMass(3, volume) for volume in volumes)
    if (not interface or lower[axis + 3] > at + tolerance or upper[axis] < at - tolerance
            or not math.isclose(actual_volume, original_volume, rel_tol=1e-8, abs_tol=1e-11)):
        raise ValueError(tr('Не удалось получить общую плоскую границу с сохранением объёма детали.',
                            'Could not create a shared planar interface while preserving the original volume.'))
    originals = {tag for tags in groups.values() for tag in tags}
    descendants = _exterior_mapping(originals, boundaries[0] ^ boundaries[1], tolerance)
    occ.remove([(3, body)], recursive=True)
    # Remove the excess plane and any remaining geometry outside the two solids.
    for dim in (2, 1, 0):
        occ.synchronize()
        retained = set(gmsh.model.getBoundary(gmsh.model.getEntities(dim + 1), combined=False, oriented=False))
        leftovers = set(gmsh.model.getEntities(dim)) - retained
        if leftovers:
            occ.remove(sorted(leftovers), recursive=True)
    occ.synchronize()
    exterior = {name: sorted({child for tag in tags for child in descendants[tag]}) for name, tags in groups.items()}
    return volumes, interface, exterior, at
