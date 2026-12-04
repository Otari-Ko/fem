"""Workbench preview of the reference lumped mass used by FEM."""

from functools import lru_cache
from pathlib import Path

import gmsh
import numpy as np

from locale_messages import tr
from mesh import gmsh_model


@lru_cache(maxsize=2)
def nodal_masses(path: Path, mtime_ns: int, problem: str, reduced: bool) -> tuple:
    """Return Gmsh node tags and mass per unit density, one entry per node."""
    dimension = 3 if problem == 'three_dimensional' else 2
    supported = {4, 5} if dimension == 3 else {2, 3}
    with gmsh_model(path):
        mesh = gmsh.model.mesh
        kinds = set(mesh.getElementTypes(dimension))
        volume_dimension = 3 if len(mesh.getElementTypes(3)) else 2
        if volume_dimension != dimension or not kinds or not kinds <= supported:
            raise ValueError(tr('Для узловой массы нужны Tet4/Hex8 в 3D или Tri3/Quad4 в 2D.',
                                'Nodal mass requires Tet4/Hex8 in 3D or Tri3/Quad4 in 2D.'))
        tags, xyz, _ = mesh.getNodes()
        order = np.argsort(tags)
        tags = tags[order]
        coordinates = xyz.reshape(-1, 3)[order, :dimension]
        mass = np.zeros(len(tags))
        for kind in sorted(kinds):
            corners = mesh.getElementProperties(kind)[3]
            elements = np.searchsorted(tags, mesh.getElementsByType(kind)[1]).reshape(-1, corners)
            if kind in (2, 4):
                if not reduced:
                    raise ValueError(tr('Для Tri3 и Tet4 требуется одноточечное интегрирование.',
                                        'Tri3 and Tet4 require one-point integration.'))
                quadrature = 'Gauss1'
            else:
                quadrature = 'CompositeGauss1' if reduced else 'CompositeGauss2'
            points, weights = mesh.getIntegrationPoints(kind, quadrature)
            _, values, _ = mesh.getBasisFunctions(kind, points, 'Lagrange')
            _, gradients, _ = mesh.getBasisFunctions(kind, points, 'GradLagrange')
            shape = values.reshape(-1, corners)
            gradient = gradients.reshape(-1, corners, 3)[:, :, :dimension]
            for start in range(0, len(elements), 16384):
                cells = elements[start:start + 16384]
                x = coordinates[cells]
                # FEM uses its element quadrature in both integrals, including the
                # circumferential weight for the axisymmetric Quad4.
                jacobian = np.einsum('eni,gna->egia', x, gradient)
                volume = np.abs(np.linalg.det(jacobian)) * weights
                if problem == 'axisymmetric':
                    volume *= 2 * np.pi * (x[:, :, 0] @ shape.T)
                diagonal = volume @ (shape ** 2)
                total = volume.sum(axis=1)
                diagonal_sum = diagonal.sum(axis=1)
                if np.any(~np.isfinite(diagonal_sum) | (diagonal_sum <= 0)) or np.any(diagonal < 0):
                    raise ValueError(tr('Нельзя вычислить узловую массу для вырожденных элементов.',
                                        'Could not compute nodal mass for degenerate elements.'))
                np.add.at(mass, cells.ravel(), (diagonal * (total / diagonal_sum)[:, None]).ravel())
    return tags, mass


def mass_report(path: Path, problem: str, rule: str, density: float | None, node_tag: int | None,
                node_mass: float | None = None) -> dict:
    if node_mass is not None:
        with gmsh_model(path):
            tags = gmsh.model.mesh.getNodes()[0]
        result = {'total': len(tags) * node_mass, 'minimum': node_mass, 'maximum': node_mass}
        if node_tag is not None and node_tag in tags:
            result['node_mass'] = node_mass
        return result
    tags, mass = nodal_masses(path, path.stat().st_mtime_ns, problem, rule == 'reduced')
    result = {
        'total': float(mass.sum() * density),
        'minimum': float(mass.min() * density),
        'maximum': float(mass.max() * density),
    }
    if node_tag is not None:
        index = int(np.searchsorted(tags, node_tag))
        if index < len(tags) and int(tags[index]) == node_tag:
            result['node_mass'] = float(mass[index] * density)
    return result
