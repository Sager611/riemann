#!/usr/bin/env python3
"""Convert a rows58 floating candidate into integer input for exact.py (no validation claim)."""

import argparse
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

GRID = 10**12


def main() -> None:
    """Check contact convention and round contracted noncontacts to the grid."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    points: NDArray[np.float64] = np.load(args.source, allow_pickle=False)
    if points.ndim != 2 or points.shape[0] < 3 or points.shape[1] not in (6, 7, 8):
        parser.error("invalid point-array shape")
    n = points.shape[1]
    contacts = np.zeros((3, n))
    contacts[:, :2] = [(0, np.sqrt(3) / 3), (-1 / 2, -np.sqrt(3) / 6),
                       (1 / 2, -np.sqrt(3) / 6)]
    if not np.allclose(points[:3], contacts, atol=1e-12, rtol=0) or not np.isfinite(points).all():
        parser.error("wrong contact convention or non-finite input")
    with args.destination.open("x") as destination:
        print(n, GRID, file=destination)
        for row in points[3:]:
            print(*(round(float(v) * (1 - 1e-9) * GRID) for v in row), file=destination)


if __name__ == "__main__":
    main()
