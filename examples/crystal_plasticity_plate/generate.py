#!/usr/bin/env python3
"""Reproduce the perforated Hex8 plate and its self-contained run config."""

import json
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from gen_polycrystal import write_mesh


def generate():
    """Map a circular inner contour to a rectangle and extrude two layers."""
    # Counterclockwise perimeter; each corner belongs to exactly one side.
    sides = [((2.0, -1.0), (2.0, 1.0), 8, "right_grip"),
             ((2.0, 1.0), (-2.0, 1.0), 16, "upper_edge"),
             ((-2.0, 1.0), (-2.0, -1.0), 8, "left_grip"),
             ((-2.0, -1.0), (2.0, -1.0), 16, "lower_edge")]
    contour = []
    for start, end, count, name in sides:
        for i in range(count):
            t = i / count
            contour.append((start[0] * (1 - t) + end[0] * t,
                            start[1] * (1 - t) + end[1] * t, name))
    nt, nr, nz = len(contour), 6, 2

    def node(i, j, k):
        return 1 + i % nt + nt * (j + (nr + 1) * k)

    nodes = []
    for k in range(nz + 1):
        for j in range(nr + 1):
            t = j / nr
            for x, y, _ in contour:
                radius = math.hypot(x, y)
                scale = t + (1 - t) * 0.4 / radius
                nodes.append((scale * x, scale * y, -0.2 + 0.4 * k / nz))

    sites = [(-1.45, -0.55), (-0.55, -0.70), (0.55, -0.65), (1.45, -0.45),
             (-1.40, 0.55), (-0.45, 0.65), (0.55, 0.65), (1.45, 0.55)]
    regions = {i + 1: [] for i in range(len(sites))}
    boundaries = {name: [] for name in
                  ("left_grip", "right_grip", "upper_edge", "lower_edge",
                   "hole_wall", "front", "back")}
    for k in range(nz):
        for j in range(nr):
            for i in range(nt):
                # Radial direction followed by counterclockwise direction
                # gives a positive reference Jacobian.
                c = (node(i, j, k), node(i, j + 1, k),
                     node(i + 1, j + 1, k), node(i + 1, j, k),
                     node(i, j, k + 1), node(i, j + 1, k + 1),
                     node(i + 1, j + 1, k + 1), node(i + 1, j, k + 1))
                xy = [sum(nodes[n - 1][a] for n in c) / 8 for a in range(2)]
                grain = 1 + min(range(len(sites)),
                                key=lambda g: math.dist(xy, sites[g]))
                regions[grain].append(c)
                if j == 0:
                    boundaries["hole_wall"].append(tuple(c[n] for n in (3, 0, 4, 7)))
                if j == nr - 1:
                    boundaries[contour[i][2]].append(tuple(c[n] for n in (1, 2, 6, 5)))
                if k == 0:
                    boundaries["front"].append(tuple(c[n] for n in (0, 3, 2, 1)))
                if k == nz - 1:
                    boundaries["back"].append(tuple(c[n] for n in (4, 5, 6, 7)))
    assert all(regions.values())
    return nodes, regions, boundaries


def config():
    """Keep every orientation inline: only JSON and MSH are runtime inputs."""
    angles = [(0.0, 0.0, 0.0), (0.4, 0.7, 1.2), (1.1, 1.0, 0.3),
              (2.0, 0.6, 1.5), (0.8, 1.4, 2.2), (2.7, 0.9, 0.5),
              (1.6, 1.2, 2.8), (3.4, 0.4, 1.8)]
    params = dict(c11=107300.0, c12=60900.0, c44=28300.0, eta=5.0, p=2.0,
                  h0=534.0, tau0=60.0, taus=108.0, q=1.4,
                  preserve_plastic_volume=True, use_elastic_slip_geometry=True)
    materials = {f"crystal_{i:02d}": {
        "type": "crystal_plasticity", "groups": [f"grain_{i:04d}"],
        "orientation": {"type": "euler_bunge", "angles": list(a)},
        "params": params.copy()} for i, a in enumerate(angles, 1)}
    out = "../../build/crystal_plasticity_plate"
    return {
        "mesh": {"path": "plate.msh", "problem_type": "three_dimensional",
                 "density": 2.7, "default_integration": {"rule": "full"}},
        "materials": materials,
        "boundary_conditions": {
            "amplitudes": {
                "grip_cycle": {"type": "table", "points": [
                    [0.0, 0.0], [0.02, 0.25], [0.06, 1.0],
                    [0.08, 1.0], [0.12, 0.0]]},
                "pressure_cycle": {"type": "table", "points": [
                    [0.0, 0.0], [0.03, 1.0], [0.08, 1.0], [0.12, 0.0]]}},
            "boundary": [
                {"kind": "dirichlet", "group": "left_grip",
                 "fix": ["x", "y", "z"], "value": 0.0},
                {"kind": "dirichlet", "group": "right_grip",
                 "fix": ["x", "y"], "value": [0.04, 0.012, 0.0],
                 "amplitude": "grip_cycle"},
                {"kind": "dirichlet", "group": "right_grip",
                 "fix": ["z"], "value": 0.0},
                {"kind": "pressure", "group": "hole_wall", "value": 20.0,
                 "amplitude": "pressure_cycle"}]},
        "time": {"dt": 0.00004, "t_end": 0.12, "damping": 100.0},
        "output": {"directory": out, "stem": "plate", "every_n_steps": 250,
                   "fields": ["region_id", "mean_odqvist", "von_mises", "cauchy_stress"]},
        "probes": {"csv": out + "/history.csv", "every_n_steps": 25,
                   "fields": [
                       {"type": "displacement", "name": "u_right_x",
                        "node_set": "right_grip", "component": 0},
                       {"type": "displacement", "name": "u_right_y",
                        "node_set": "right_grip", "component": 1},
                       {"type": "reaction", "name": "F_right_x",
                        "node_set": "right_grip", "component": 0},
                       {"type": "reaction", "name": "F_right_y",
                        "node_set": "right_grip", "component": 1},
                       {"type": "reaction", "name": "F_left_x",
                        "node_set": "left_grip", "component": 0}]}}


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    nodes, regions, boundaries = generate()
    write_mesh(here / "plate.msh", 3, nodes, regions, boundaries)
    text = json.dumps(config(), indent=2)
    # Keep scalar arrays (angles, component lists, table rows) on one line.
    text = re.sub(r"\[\s+([^\[\]{}]+?)\s+\]",
                  lambda m: "[" + " ".join(m.group(1).split()) + "]", text)
    (here / "load_cycle.json").write_text(text + "\n", encoding="utf-8")
    print(f"{len(nodes)} nodes, {sum(map(len, regions.values()))} Hex8, "
          f"{len(regions)} grains; counts = {[len(v) for v in regions.values()]}")
