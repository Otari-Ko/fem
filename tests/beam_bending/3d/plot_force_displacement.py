#!/usr/bin/env python3
"""Plot the tip-force vs tip-displacement curves for the three 3D
beam-bending tests on a single axis. Exact analogue of the 2D plot
script — reads beam_3d_*/history.csv instead of beam_*/history.csv.

Usage (from the project root, after running ctest):
    python3 tests/beam_bending/3d/plot_force_displacement.py
"""
import argparse
import csv
import os
import sys

import matplotlib.pyplot as plt

CASES = [
    ("beam_3d_full_integration",  "full 2x2x2"),
    ("beam_3d_reduced_no_stab",   "reduced 1-pt, no stab"),
    ("beam_3d_reduced_with_stab", "reduced 1-pt + Ganzenmueller"),
]


def read_history(path):
    u, f = [], []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            u.append(float(row["tip_uy"]))
            f.append(float(row["tip_fy"]))
    return u, f


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base", default="build/output",
        help="directory containing <stem>/history.csv (default: build/output)",
    )
    parser.add_argument(
        "--out", default="beam_3d_force_displacement.png",
        help="output image file",
    )
    args = parser.parse_args()

    fig, ax = plt.subplots(figsize=(8, 5))
    any_loaded = False
    for stem, label in CASES:
        path = os.path.join(args.base, stem, "history.csv")
        if not os.path.exists(path):
            print(f"skip: {path} not found", file=sys.stderr)
            continue
        u, f = read_history(path)
        ax.plot(u, f, label=label, linewidth=1.5)
        any_loaded = True

    if not any_loaded:
        print("no history files found; run the 3D beam tests first",
              file=sys.stderr)
        return 1

    ax.set_xlabel("tip displacement u_y")
    ax.set_ylabel("tip y-reaction F_y")
    ax.set_title("3D cantilever beam: tip force vs tip displacement")
    ax.axhline(0, color="k", linewidth=0.5)
    ax.axvline(0, color="k", linewidth=0.5)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
