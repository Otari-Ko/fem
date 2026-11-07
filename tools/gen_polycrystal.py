#!/usr/bin/env python3
"""Structured Quad4/Hex8 polycrystals, Gmsh 4.1 ASCII and Bunge CSV."""

import argparse
import csv
import itertools
import math
from pathlib import Path
import random


def generate(size, cells, grains, seed):
    """Return nodes, nonempty grain cells, exterior facets and Bunge angles."""
    dim = len(size)
    rng = random.Random(seed)
    sites = [tuple(rng.random() * length for length in size) for _ in range(grains)]
    nx, ny = cells[:2]

    def node(i, j, k=0):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)

    nodes = []
    for reverse_index in itertools.product(*(range(n + 1) for n in reversed(cells))):
        index = tuple(reversed(reverse_index))
        xyz = tuple(i / n * length for i, n, length in zip(index, cells, size))
        nodes.append(xyz + (0.0,) * (3 - dim))

    offsets = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
    faces = [(3, 0), (1, 2), (0, 1), (2, 3)]
    if dim == 3:
        offsets += [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        faces = [(3, 0, 4, 7), (1, 2, 6, 5), (0, 1, 5, 4),
                 (2, 3, 7, 6), (0, 3, 2, 1), (4, 5, 6, 7)]
    boundaries = {axis + side: [] for axis in "xyz"[:dim] for side in ("min", "max")}
    regions = {}
    # shortcut: cell-centre Voronoi gives stepped interfaces; use an external
    # conforming mesher when smooth grain boundaries are required.
    for reverse_index in itertools.product(*(range(n) for n in reversed(cells))):
        index = tuple(reversed(reverse_index))
        centre = tuple((i + 0.5) / n * length for i, n, length in zip(index, cells, size))
        grain = 1 + min(range(grains), key=lambda g: math.dist(centre, sites[g]))
        i, j, k = index + (0,) * (3 - dim)
        connectivity = tuple(node(i + di, j + dj, k + dk) for di, dj, dk in offsets)
        regions.setdefault(grain, []).append(connectivity)
        for axis in range(dim):
            for side in range(2):
                if index[axis] == (0 if side == 0 else cells[axis] - 1):
                    name = "xyz"[axis] + ("min", "max")[side]
                    boundaries[name].append(tuple(connectivity[n] for n in faces[2 * axis + side]))

    regions = dict(sorted(regions.items()))
    angles = {g: (math.tau * rng.random(), math.acos(2 * rng.random() - 1),
                  math.tau * rng.random()) for g in regions}
    assert len(nodes) == math.prod(n + 1 for n in cells)
    assert sum(map(len, regions.values())) == math.prod(cells)
    assert all(len(facets) == math.prod(cells) // cells[a // 2]
               for a, facets in enumerate(boundaries.values()))
    assert all(1 <= n <= len(nodes) for elements in regions.values() for e in elements for n in e)
    assert all(0 <= p1 < math.tau and 0 <= P <= math.pi and 0 <= p2 < math.tau
               for p1, P, p2 in angles.values())
    return nodes, regions, boundaries, angles


def write_mesh(path, dim, nodes, regions, boundaries):
    """Write discrete entities, shared nodes and exterior facets for fem."""
    groups = [(dim - 1, tag, name, elements)
              for tag, (name, elements) in enumerate(boundaries.items(), 1)]
    groups += [(dim, tag, f"grain_{tag:04d}", elements) for tag, elements in regions.items()]
    owners = {}
    for grain, elements in regions.items():
        for element in elements:
            for n in element:
                owners.setdefault(n, grain)
    node_blocks = {}
    for n, grain in sorted(owners.items()):
        node_blocks.setdefault(grain, []).append(n)
    assert len(owners) == len(nodes)
    with path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$PhysicalNames\n")
        out.write(f"{len(groups)}\n")
        for d, tag, name, _ in groups:
            out.write(f'{d} {tag} "{name}"\n')
        counts = [0] * 4
        counts[dim - 1], counts[dim] = len(boundaries), len(regions)
        out.write("$EndPhysicalNames\n$Entities\n" + " ".join(map(str, counts)) + "\n")
        for _, tag, _, elements in groups:
            points = [nodes[n - 1] for e in elements for n in e]
            bbox = [min(p[a] for p in points) for a in range(3)]
            bbox += [max(p[a] for p in points) for a in range(3)]
            out.write(f"{tag} " + " ".join(f"{v:.17e}" for v in bbox) + f" 1 {tag} 0\n")
        out.write(f"$EndEntities\n$Nodes\n{len(node_blocks)} {len(nodes)} 1 {len(nodes)}\n")
        for grain, tags in node_blocks.items():
            out.write(f"{dim} {grain} 0 {len(tags)}\n")
            out.writelines(f"{n}\n" for n in tags)
            for n in tags:
                out.write(" ".join(f"{x:.17e}" for x in nodes[n - 1]) + "\n")
        total = sum(len(elements) for _, _, _, elements in groups)
        out.write(f"$EndNodes\n$Elements\n{len(groups)} {total} 1 {total}\n")
        element_tag = 1
        for d, tag, _, elements in groups:
            element_type = {1: 1, 2: 3, 3: 5}[d]
            out.write(f"{d} {tag} {element_type} {len(elements)}\n")
            for element in elements:
                out.write(f"{element_tag} " + " ".join(map(str, element)) + "\n")
                element_tag += 1
        out.write("$EndElements\n")


def rotate_z90(nodes, boundaries, angles):
    """Rotate a 3D sample and its crystal axes by +90 degrees about global z."""
    rotated_names = {"xmin": "ymin", "xmax": "ymax", "ymin": "xmax", "ymax": "xmin",
                     "zmin": "zmin", "zmax": "zmax"}
    nodes = [(-y, x, z) for x, y, z in nodes]
    boundaries = {rotated_names[name]: facets for name, facets in boundaries.items()}
    # In Q = Rz(phi1) Rx(Phi) Rz(phi2), the sample rotation acts on the left.
    angles = {g: ((p1 + math.pi / 2) % math.tau, P, p2)
              for g, (p1, P, p2) in angles.items()}
    return nodes, boundaries, angles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dim", type=int, choices=(2, 3), required=True)
    parser.add_argument("--size", type=float, nargs="+", required=True, help="Lx Ly [Lz]")
    parser.add_argument("--cells", type=int, nargs="+", required=True, help="nx ny [nz]")
    parser.add_argument("--grains", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True, help="output stem, without extension")
    parser.add_argument("--rotate-z90", action="store_true", help="rotate the 3D sample about global +z")
    args = parser.parse_args()
    if args.rotate_z90 and args.dim != 3:
        parser.error("--rotate-z90 requires --dim 3")
    if len(args.size) != args.dim or len(args.cells) != args.dim:
        parser.error("--size and --cells must each have --dim components")
    if any(not math.isfinite(x) or x <= 0 for x in args.size):
        parser.error("--size must contain finite positive lengths")
    if any(n <= 0 for n in args.cells) or args.grains <= 0:
        parser.error("--cells and --grains must be positive")
    if not math.isfinite(math.prod(args.size)) or math.prod(args.size) == 0:
        parser.error("block measure must be finite and positive")
    jacobian = math.prod(length / n for length, n in zip(args.size, args.cells)) / 2**args.dim
    if not math.isfinite(jacobian) or jacobian <= 0:
        parser.error("cell Jacobian must be finite and positive")
    nodes, regions, boundaries, angles = generate(args.size, args.cells, args.grains, args.seed)
    if args.rotate_z90:
        nodes, boundaries, angles = rotate_z90(nodes, boundaries, angles)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_mesh(Path(str(args.out) + ".msh"), args.dim, nodes, regions, boundaries)
    with Path(str(args.out) + "_grains.csv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("group", "phi1", "Phi", "phi2"))
        for grain, values in angles.items():
            writer.writerow((f"grain_{grain:04d}", *(f"{v:.17e}" for v in values)))
    print(f"{args.dim}D: {len(nodes)} nodes, {math.prod(args.cells)} cells, "
          f"{len(regions)}/{args.grains} nonempty grains -> {args.out}")


if __name__ == "__main__":
    main()
