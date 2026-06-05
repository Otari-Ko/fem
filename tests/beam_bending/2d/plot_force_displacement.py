#!/usr/bin/env python3
"""Plot the tip-force vs tip-displacement curves for the three
beam-bending tests on a single axis.

Each of the three beam tests writes a history.csv into its own
output/<stem>/ directory during the run. This script reads those three
files and overlays the curves, so the effect of the integration scheme
(full 2x2 vs reduced 1-pt no-stab vs reduced 1-pt + Ganzenmueller) can
be compared at a glance.

Usage (from the project root, after running ctest):
    python3 tests/beam_bending/plot_force_displacement.py

Override the output directory if you built elsewhere:
    python3 tests/beam_bending/plot_force_displacement.py \
        --base /path/to/build/output --out fd.png
"""
import argparse
import csv
import os
import sys

import matplotlib.pyplot as plt

CASES = [
    ("beam_full_integration",  "full 2x2"),
    ("beam_reduced_no_stab",   "reduced 1-pt, no stab"),
    ("beam_reduced_with_stab", "reduced 1-pt + Ganzenmueller"),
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
        "--out", default="beam_force_displacement.png",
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
        print("no history files found; run the beam tests first", file=sys.stderr)
        return 1

    ax.set_xlabel("tip displacement u_y")
    ax.set_ylabel("tip y-reaction F_y")
    ax.set_title("Cantilever beam: tip force vs tip displacement")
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
