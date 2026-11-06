#!/usr/bin/env python3
"""Convert the 163 original Kolobenko orientations to fem Bunge angles."""

import argparse
import csv
import math
from pathlib import Path

# Copied verbatim numerically from the preserved Compute_PK2_field source.
ANGLE1 = (
    1.01, 0.12, 0.27, 6.05, 4.69, 0.35, 5.57, 4.20, 6.08, 3.12,
    3.70, 4.87, 3.53, 1.54, 3.95, 1.88, 4.53, 0.57, 0.93, 5.37,
    3.53, 0.95, 5.18, 1.43, 5.58, 3.09, 5.51, 3.86, 4.56, 4.37,
    4.75, 1.22, 1.46, 0.87, 0.84, 5.85, 2.03, 0.11, 5.07, 3.63,
    2.73, 4.55, 1.16, 2.80, 0.89, 3.79, 2.05, 0.37, 2.25, 2.58,
    4.28, 0.17, 4.15, 3.95, 2.74, 1.71, 1.48, 2.54, 5.45, 1.68,
    2.98, 2.83, 1.49, 5.44, 3.26, 3.45, 2.31, 1.28, 0.73, 2.49,
    5.29, 0.68, 4.24, 4.94, 3.93, 4.60, 6.19, 3.69, 5.96, 5.79,
    1.92, 0.33, 0.98, 2.31, 2.12, 3.04, 2.94, 4.19, 0.21, 1.27,
    4.86, 0.65, 5.23, 4.69, 4.99, 3.55, 4.32, 3.24, 4.46, 0.90,
    0.26, 0.64, 4.66, 0.36, 1.99, 4.59, 0.69, 1.64, 5.23, 0.99,
    6.21, 2.34, 5.75, 3.82, 4.63, 6.27, 1.09, 5.64, 1.91, 3.19,
    1.70, 4.84, 2.31, 3.83, 2.43, 4.41, 2.57, 4.74, 5.46, 3.58,
    0.39, 2.53, 4.76, 3.47, 3.87, 2.44, 5.29, 4.85, 4.85, 5.17,
    0.13, 2.87, 4.12, 4.00, 1.53, 2.25, 1.39, 4.70, 0.72, 3.35,
    3.33, 5.27, 1.39, 5.08, 5.85, 0.66, 6.02, 2.14, 3.60, 4.68,
    6.12, 0.37, 2.35,
)

ANGLE2 = (
    1.70, 1.95, 1.47, 0.36, 1.68, 2.28, 0.59, 1.42, 2.19, 0.76,
    2.17, 1.97, 2.76, 0.32, 1.80, 1.49, 2.11, 1.89, 0.86, 1.42,
    2.03, 2.00, 2.01, 1.54, 2.14, 0.72, 2.37, 1.95, 1.41, 1.39,
    1.58, 2.56, 2.17, 1.25, 1.10, 1.99, 0.79, 1.24, 1.13, 2.78,
    1.27, 2.19, 1.99, 2.02, 2.78, 1.74, 1.08, 2.90, 2.28, 2.23,
    2.11, 2.60, 2.34, 0.66, 1.44, 1.28, 2.23, 1.45, 2.74, 1.24,
    2.10, 2.19, 2.04, 2.13, 1.05, 1.30, 2.03, 2.03, 1.06, 2.11,
    1.90, 2.77, 1.90, 2.18, 1.60, 2.14, 2.20, 0.99, 0.72, 2.34,
    2.65, 2.66, 1.12, 2.57, 2.27, 2.27, 1.73, 0.78, 1.43, 2.49,
    1.97, 2.02, 0.42, 1.50, 1.36, 1.93, 2.19, 0.42, 1.76, 1.38,
    0.12, 1.85, 1.59, 0.36, 2.32, 2.15, 0.26, 1.84, 0.46, 1.47,
    0.84, 1.06, 1.16, 2.28, 1.72, 1.64, 1.90, 2.20, 1.09, 1.54,
    0.92, 1.94, 1.56, 1.70, 1.61, 0.56, 1.82, 1.06, 0.68, 0.52,
    2.24, 0.80, 3.03, 2.80, 0.35, 2.80, 0.87, 2.04, 1.60, 1.67,
    0.20, 1.98, 0.75, 1.71, 1.12, 1.06, 2.57, 0.68, 0.88, 0.82,
    1.65, 0.92, 0.12, 2.25, 1.55, 2.12, 1.72, 1.30, 0.12, 1.46,
    1.34, 1.18, 1.19,
)

ANGLE3 = (
    2.97, 5.12, 2.77, 0.28, 2.54, 2.78, 1.60, 3.87, 1.43, 5.37,
    6.03, 4.90, 0.50, 5.51, 4.49, 1.51, 1.57, 2.10, 5.81, 4.13,
    2.04, 2.17, 1.70, 1.26, 5.23, 0.45, 1.28, 3.85, 4.83, 6.26,
    0.68, 2.13, 5.93, 5.56, 5.68, 0.34, 1.82, 4.30, 6.15, 5.60,
    3.91, 5.43, 4.46, 5.76, 4.79, 1.75, 1.98, 5.49, 6.03, 6.21,
    1.87, 6.15, 4.30, 6.23, 5.16, 0.38, 0.87, 1.36, 0.24, 1.46,
    4.15, 1.80, 4.40, 4.81, 2.00, 4.45, 0.28, 2.99, 5.58, 0.53,
    2.56, 0.66, 2.56, 0.08, 2.82, 0.18, 3.75, 3.12, 0.84, 5.68,
    2.17, 2.68, 5.51, 2.53, 2.23, 6.18, 1.07, 1.42, 4.90, 3.87,
    0.25, 3.58, 5.86, 2.45, 2.34, 0.51, 3.35, 1.43, 2.09, 6.02,
    4.53, 5.06, 0.14, 2.30, 3.28, 3.71, 1.11, 3.94, 0.96, 4.55,
    2.45, 2.95, 2.49, 4.48, 5.83, 1.04, 2.64, 1.98, 5.28, 2.42,
    0.15, 2.08, 0.22, 0.06, 2.68, 0.58, 0.29, 5.50, 2.01, 4.83,
    5.49, 4.59, 5.76, 1.46, 0.78, 1.42, 4.71, 1.67, 3.38, 1.27,
    2.90, 4.73, 3.26, 2.47, 3.18, 2.97, 0.33, 2.42, 3.76, 2.20,
    0.70, 4.12, 4.45, 0.33, 3.79, 4.08, 3.25, 4.37, 5.50, 2.26,
    2.45, 1.55, 3.70,
)


def kolobenko_orientation(phi1, phi2, phi3):
    """Crystal-to-global Rz(phi3) Ry(-phi2) Rz(-phi1), as in Fortran."""
    c1, s1 = math.cos(phi1), math.sin(phi1)
    c2, s2 = math.cos(phi2), math.sin(phi2)
    c3, s3 = math.cos(phi3), math.sin(phi3)
    return ((c3*c2*c1 + s3*s1, c3*c2*s1 - s3*c1, -c3*s2),
            (s3*c2*c1 - c3*s1, s3*c2*s1 + c3*c1, -s3*s2),
            (s2*c1, s2*s1, c2))


def bunge_orientation(phi1, Phi, phi2):
    """Return Q = transpose(g), using the same Bunge convention as fem."""
    c1, s1 = math.cos(phi1), math.sin(phi1)
    c2, s2 = math.cos(phi2), math.sin(phi2)
    C, S = math.cos(Phi), math.sin(Phi)
    return ((c1*c2 - s1*s2*C, -c1*s2 - s1*c2*C, s1*S),
            (s1*c2 + c1*s2*C, -s1*s2 + c1*c2*C, -c1*S),
            (s2*S, c2*S, C))


def to_bunge(Q):
    """Invert Q = transpose(g); choose phi2 = 0 at either singular pole."""
    g = tuple(zip(*Q))
    Phi = math.acos(max(-1.0, min(1.0, g[2][2])))
    if math.sin(Phi) > 1e-12:
        phi1 = math.atan2(g[2][0], -g[2][1])
        phi2 = math.atan2(g[0][2], g[1][2])
    else:
        phi1 = math.atan2(g[0][1], g[0][0])
        phi2 = 0.0
    return phi1 % math.tau, Phi, phi2 % math.tau


def convert():
    """Return 163 Bunge triples and assert matrix agreement to 1e-12."""
    assert len(ANGLE1) == len(ANGLE2) == len(ANGLE3) == 163
    result = []
    max_error = 0.0
    for triple in zip(ANGLE1, ANGLE2, ANGLE3):
        Q = kolobenko_orientation(*triple)
        angles = to_bunge(Q)
        restored = bunge_orientation(*angles)
        error = max(abs(Q[i][j] - restored[i][j]) for i in range(3) for j in range(3))
        assert error < 1e-12, (triple, error)
        assert 0 <= angles[0] < math.tau and 0 <= angles[1] <= math.pi and 0 <= angles[2] < math.tau
        max_error = max(max_error, error)
        result.append(angles)
    return result, max_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1]
                        / "examples/polycrystal_shear_2d/kolobenko_grains_bunge.csv")
    args = parser.parse_args()
    angles, max_error = convert()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("group", "phi1", "Phi", "phi2"))
        for grain, values in enumerate(angles, 1):
            writer.writerow((f"grain_{grain:04d}", *(f"{v:.17e}" for v in values)))
    print(f"163 orientations, max matrix error = {max_error:.3e} -> {args.out}")


if __name__ == "__main__":
    main()
