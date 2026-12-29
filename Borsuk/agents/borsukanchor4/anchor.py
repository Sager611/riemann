"""Sampler for an unrestricted four-anchor body, unit diameter coordinates."""

import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats.qmc import Sobol

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukfive4"
sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from contact import inv, mul, transpose
from independent import KISSAT as KISSAT
from independent import lower as lower
from solve import colorable as colorable
from solve import distances as distances

A = NDArray[np.float64]
I64 = NDArray[np.int64]
RADII = [".3625", ".360", ".357"]
KINDS = ["regular", "one", "two", "adjacent", "star"]
SCALE = 10**7


def mat(r: str, kind: str) -> list[list[Q]]:
    a = 16 * (Q(3, 8) - Q(r))
    t = a / (1 - a / 2)
    if kind == "regular":
        q = [a / 6] * 6
    elif kind == "one":
        q = [t] + [Q()] * 5
    elif kind == "two":
        q = [a / 2, Q(), Q(), Q(), Q(), a / 2]
    else:
        mask = [int(i == 0 and (kind == "star" or j < 3)) for i, j in combinations(range(4), 2)]
        lo, hi = 0, t * 10**12 // 1 + 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            g = [[Q(i == j) for j in range(4)] for i in range(4)]
            for k, (i, j) in enumerate(combinations(range(4), 2)):
                g[i][j] = g[j][i] = Q(mask[k] * mid, 10**12)
            if (1 - 1 / sum(map(sum, inv(g)))) / 2 >= Q(r):
                lo = mid
            else:
                hi = mid
        q = [Q(max(0, lo - 1) * v, 10**12) for v in mask]
    D = [[Q(i == j) for j in range(4)] for i in range(4)]
    for v, (i, j) in zip(q, combinations(range(4), 2), strict=True):
        D[i][j] = D[j][i] = v
    return D


def gram(r: str, kind: str) -> tuple[Q, list[list[Q]]]:
    d = mat(r, kind)
    den = sum(map(sum, inv(d, positive=True)))
    R = (1 - 1 / den) / 2
    assert Q(r) <= R <= Q(r) + Q(1, 10**9)
    G = [[(v - 1 / den) / 2 for v in row] for row in d]
    return R, G


def lens(r: str, kind: str) -> tuple[A, Q, list[list[Q]]]:
    R, G = gram(r, kind)
    e, u = np.linalg.eigh(np.array(G, float))
    return np.c_[u[:, 1:] * np.sqrt(e[1:]), np.zeros(4)], R, G


def points(r: str, kind: str, n: int) -> I64:
    p, R, _ = lens(r, kind)
    z = Sobol(3, scramble=True, seed=781).random_base2((n - 1).bit_length())[:n]
    m = z[:, 0]
    a, b = z[:, 1] * 2 * np.pi, z[:, 2] * 2 * np.pi
    d = np.c_[
        np.sqrt(m) * np.sin(a),
        np.sqrt(m) * np.cos(a),
        np.sqrt(1 - m) * np.sin(b),
        np.sqrt(1 - m) * np.cos(b),
    ]
    c = (d @ p.T).min(1)
    radius = np.minimum(c + np.sqrt(1 - float(R) + c * c), 0.5 / np.maximum(-d[:, 3], 0.1))
    return np.rint(SCALE * (1 - 2e-6) * radius[:, None] * d).astype(np.int64)


def frame(r: str, kind: str) -> list[list[int]]:
    p, _, _ = lens(r, kind)
    return [[round(v * 10**13) for v in row[:3]] for row in p]


def verify_lens(r: str, kind: str, x: I64, stored: list[list[int]] | None = None) -> None:
    _, G = gram(r, kind)
    sites = frame(r, kind) if stored is None else stored
    assert len(sites) == 4 and all(
        len(row) == 3 and all(type(v) is int for v in row) for row in sites
    )
    W = [[Q(v, 10**13) for v in row] for row in sites]
    h = inv(W[:3])
    z = mul(mul(h, [a[:3] for a in G[:3]]), transpose(h))
    assert max(sum(abs(a - Q(i == j)) for j, a in enumerate(row)) for i, row in enumerate(z)) < Q(
        1,
        10**9,
    )
    lam = list(map(sum, inv(mat(r, kind))))
    q = mul([[-v / lam[3] for v in lam[:3]]], W[:3])[0]
    assert sum(abs(a - b) for a, b in zip(q, W[3], strict=True)) < Q(1, 10**9)
    assert x.min() > -SCALE and x.max() < SCALE and x[:, 3].min() >= -SCALE // 2
    for row in W:
        assert sum(a * a for a in row) < 1
        y = np.array([v * 10**9 // 1 for v in row] + [0], np.int64)
        # Coordinate bound before taking any squared distance.
        assert np.abs(y).max() < 10**9
        diff = x * 100 - y
        assert np.abs(diff).max() < 1200000000
        assert ((diff * diff).sum(1)).max() <= (10**9 - 6) ** 2
