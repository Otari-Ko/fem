"""Sample reference facets for the Workbench boundary-condition overlay."""

from functools import lru_cache
from pathlib import Path

import gmsh
import numpy as np

from mesh import cell_facets, gmsh_model


def _sample_face(blocks: list[np.ndarray], tags: np.ndarray, xyz: np.ndarray) -> list:
    if not blocks:
        return []
    center_blocks, normal_blocks, points = [], [], []
    for block in blocks:
        vertices = xyz[np.searchsorted(tags, block)]
        center_blocks.append(vertices.mean(axis=1))
        points.append(vertices.reshape(-1, 3))
        if block.shape[1] == 2:
            tangent = vertices[:, 1] - vertices[:, 0]
            normal = np.column_stack((tangent[:, 1], -tangent[:, 0], np.zeros(len(tangent))))
        else:
            # Twice the oriented area, for either a triangle or a quadrilateral.
            normal = np.cross(vertices[:, 2] - vertices[:, 0], vertices[:, -1] - vertices[:, 1])
        normal_blocks.append(normal)
    centers = np.concatenate(center_blocks)
    normals = np.concatenate(normal_blocks)
    weights = np.linalg.norm(normals, axis=1)
    indices = np.flatnonzero(weights > 0)
    if not len(indices):
        return []
    centers, normals, weights = (array[indices] for array in (centers, normals, weights))
    stops = np.cumsum([len(block) for block in blocks])

    def sample(index, length):
        row = indices[index]
        block = int(np.searchsorted(stops, row, side='right'))
        facet = blocks[block][row - (stops[block - 1] if block else 0)]
        return facet, centers[index], normals[index], length

    largest = int(weights.argmax())
    center = np.average(centers, axis=0, weights=weights)
    first = int(np.argmin(np.sum((centers - center) ** 2, axis=1)))
    flat = np.concatenate(points)
    span = float(np.linalg.norm(np.ptp(flat, axis=0)))
    tolerance = max(span * 1e-5, float(np.max(np.abs(flat))) * (64 * np.finfo(float).eps))
    normal = normals[largest] / weights[largest]
    departures = (flat - centers[largest]) @ normal
    if np.max(np.abs(departures)) <= tolerance:
        return [sample(first, None)]

    # Farthest-point sampling keeps the markers spread out on curved faces.
    candidates = [first]
    nearest = np.sum((centers - centers[first]) ** 2, axis=1)
    for _ in range(5):
        index = int(nearest.argmax())
        if nearest[index] <= tolerance ** 2:
            break
        candidates.append(index)
        nearest = np.minimum(nearest, np.sum((centers - centers[index]) ** 2, axis=1))
    sampled_centers = centers[candidates]
    lengths = np.full(len(candidates), span * 0.18)
    if len(candidates) > 1:
        spacing = np.linalg.norm(sampled_centers[:, None] - sampled_centers, axis=2)
        np.fill_diagonal(spacing, np.inf)
        lengths = np.minimum(lengths, spacing.min(axis=1) * 0.30)
    return [sample(i, float(length)) for i, length in zip(candidates, lengths)]


def _connected_faces(entities: list[int], samples: dict, nodes: dict, is_3d: bool):
    """Rejoin connected patches of a boundary group split by a grain interface."""
    remaining = set(entities)
    while remaining:
        seed = min(remaining)
        remaining.remove(seed)
        connected = []
        frontier = [seed]
        while frontier:
            entity = frontier.pop()
            connected.append(entity)
            _, center, normal, limit = samples[entity][0]
            for other in sorted(remaining):
                if len(nodes[entity] & nodes[other]) < (2 if is_3d else 1):
                    continue
                _, neighbor, neighbor_normal, neighbor_limit = samples[other][0]
                if limit is None and neighbor_limit is None:
                    same_direction = abs(np.dot(normal, neighbor_normal)) >= 0.999999 * (
                        np.linalg.norm(normal) * np.linalg.norm(neighbor_normal))
                    distance = np.linalg.norm(neighbor - center)
                    same_plane = abs(np.dot(neighbor - center, normal)) <= 1e-5 * distance * np.linalg.norm(normal)
                    if not same_direction or not same_plane:
                        continue
                elif limit is None or neighbor_limit is None:
                    continue
                remaining.remove(other)
                frontier.append(other)
        yield connected


@lru_cache(maxsize=2)
def boundary_markers(path: Path, mtime_ns: int) -> dict:
    with gmsh_model(path):
        mesh = gmsh.model.mesh
        is_3d = bool(len(mesh.getElementTypes(3)))
        dimension = 3 if is_3d else 2
        tags, xyz, _ = mesh.getNodes()
        order = np.argsort(tags)
        tags = tags[order]
        xyz = xyz.reshape(-1, 3)[order]
        samples, face_facets, face_nodes = {}, {}, {}
        physical_groups = {}
        for _, tag in gmsh.model.getPhysicalGroups(dimension - 1):
            name = gmsh.model.getPhysicalName(dimension - 1, tag) or f'{dimension - 1}:{tag}'
            entities = gmsh.model.getEntitiesForPhysicalGroup(dimension - 1, tag).tolist()
            physical_groups[name] = entities
            for entity in entities:
                if entity not in samples:
                    types, _, nodes = mesh.getElements(dimension - 1, entity)
                    facets = [block.reshape(-1, int(kind) + 1) for kind, block in zip(types, nodes)
                              if kind in ((2, 3) if is_3d else (1,))]
                    face_facets[entity] = facets
                    face_nodes[entity] = {node for block in facets for node in block.ravel()}
                    samples[entity] = _sample_face(facets, tags, xyz)
        patches = {}
        groups = {}
        for name, entities in physical_groups.items():
            groups[name] = []
            for component in _connected_faces([entity for entity in entities if samples[entity]], samples, face_nodes, is_3d):
                group = tuple(sorted(component))
                groups[name].append(group)
                if group not in patches:
                    patches[group] = samples[group[0]] if len(group) == 1 else _sample_face(
                        [block for entity in group for block in face_facets[entity]], tags, xyz)
        wanted = {tuple(sorted(face)) for group in patches.values() for face, *_ in group}
        if not wanted:
            return {}

        parents = {}
        wanted_nodes = np.array(sorted({node for key in wanted for node in key}))
        for elements, faces in cell_facets(dimension):
            for cell, facet in np.argwhere(np.isin(faces, wanted_nodes).all(axis=2)):
                key = tuple(sorted(faces[cell, facet]))
                if key in wanted:
                    parents[key] = None if key in parents else elements[cell]

    markers_by_face = {}
    for entities, facets in patches.items():
        markers = []
        for face, center, outward, limit in facets:
            parent = parents.get(tuple(sorted(face)))
            normal = None
            length = np.linalg.norm(outward)
            if parent is not None and length > 0:
                direction = center - xyz[np.searchsorted(tags, parent)].mean(axis=0)
                normal = (outward * (1 if np.dot(direction, outward) >= 0 else -1) / length).tolist()
            markers.append({'entity': entities[0], 'position': center.tolist(), 'outward': normal, 'max_length': limit})
        markers_by_face[entities] = markers
    return {name: [marker for patch in group for marker in markers_by_face[patch]]
            for name, group in groups.items()}
