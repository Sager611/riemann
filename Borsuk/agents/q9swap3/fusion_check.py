"""Exact interval rejection of intact anchor-aligned fusion with the 72-site obstruction."""

from fractions import Fraction as Q
from itertools import islice, permutations
from pathlib import Path
from sys import argv, path

import numpy as np
from chain_check import require, sites
from numpy.typing import NDArray

path.insert(0, str(Path(__file__).resolve().parent.parent / "q9res"))
from patch_block import _core_boxes, _surds

D = 10**7
Grid = NDArray[np.int64]


def grid(points: list[tuple[tuple[Q, Q], ...]]) -> Grid:
    """Round rational endpoint enclosures outward onto a bounded integer grid."""
    data = np.array([[((a*D).__floor__(), (b*D).__ceil__()) for a, b in row] for row in points], dtype=np.int64)
    require(data.shape == (len(points), 9, 2) and np.all(data[:, :, 0] <= data[:, :, 1]), "invalid grid")
    require(np.all(np.abs(data) <= D), "overflow envelope failed")
    return data


def main() -> None:
    """Every alignment has a certified cross-distance square >27/25."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    threshold = Q(11, 10) if argv[1:] else Q(27, 25)
    require(40*D**2 < 2**63 and 2*D**2 % threshold.denominator == 0, "integer distance scale failed")
    cap = int(2*D**2 * threshold)
    p = grid([tuple((v.lo, v.hi) for v in x) for x in sites()])
    x = grid(_core_boxes(_surds())[8:])
    weights = np.array([1] * 8 + [2], dtype=np.int64)
    count = 0
    many = permutations(range(8))
    while batch := tuple(islice(many, 128)):
        perm = np.array([(*row, 8) for row in batch])
        moved = x[:, perm, :].transpose((1, 0, 2, 3))
        for flip in (False, True):
            z = moved.copy()
            if flip:
                z[:, :, 8] = -moved[:, :, 8, ::-1]
            lo = z[:, :, None, :, 0] - p[None, None, :, :, 1]
            hi = z[:, :, None, :, 1] - p[None, None, :, :, 0]
            dist_lower = np.maximum(0, np.maximum(lo, -hi))**2 @ weights
            require(np.all(np.max(dist_lower, axis=(1, 2)) > cap), "an alignment did not hit the incompatibility cap")
            count += len(batch)
    require(count == 80640, "incomplete permutation cover")
    print(f"All {count} alignments of the old active core conflict with the 28-site hull above {threshold}")


if __name__ == "__main__":
    main()
