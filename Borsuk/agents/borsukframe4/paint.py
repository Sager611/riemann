"""Diameter-one units. Coordinates rounded inward to the 1e-7 lattice."""

import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats.qmc import Sobol

A = NDArray[np.float64]
I64 = NDArray[np.int64]
ROOT = Path(__file__).resolve().parent
RS = [0.31, 0.322, 1 / 3, 0.345, 0.355, 0.366]
SCALE = 10**7


@lru_cache(maxsize=3)
def dirs(n: int, seed: int) -> A:
    z = Sobol(d=3, scramble=True, seed=seed).random_base2((n - 1).bit_length())[:n]
    a, b, c = z[:, 0], z[:, 1] * 2 * np.pi, z[:, 2] * 2 * np.pi
    return np.c_[
        np.sqrt(a) * np.sin(b),
        np.sqrt(a) * np.cos(b),
        np.sqrt(1 - a) * np.sin(c),
        np.sqrt(1 - a) * np.cos(c),
    ]


def radii(d: A, r: float, p: A) -> A:
    if not len(p):
        return np.full(len(d), np.sqrt(r))
    s = d @ p.T
    return np.minimum(np.sqrt(r), (s + np.sqrt(1 - (p * p).sum(1) + s * s)).min(axis=1))


def sample(p: A, r: float, n: int, seed: int = 667) -> I64:
    d = dirs(n, seed)
    x = d * radii(d, r, p)[:, None]
    return np.rint(SCALE * (1 - 2e-6) * x).astype(np.int64)


def paint(x: I64, seed: int, amount: float = 1.0) -> dict[int, tuple[int, str]]:
    b = f"{len(x)} {seed} {amount}\n" + "\n".join(" ".join(map(str, row)) for row in x)
    ans = subprocess.run([ROOT / "paint"], input=b, text=True, capture_output=True, check=True)
    return {
        int(i): (int(t), col) for i, t, col in (line.split() for line in ans.stdout.splitlines())
    }


if __name__ == "__main__":
    import sys
    from time import monotonic

    n = int(sys.argv[1])
    for p, r in [(np.empty((0, 4)), 0.3), (np.vstack((np.eye(4)[:3], -np.eye(4)[:3])) / 2, 1 / 3)]:
        start = monotonic()
        v = paint(sample(p, r, n), 141)
        print(r, [(k, z[0]) for k, z in v.items()], round(monotonic() - start, 2), flush=True)
