"""Exact interval transfer and clipping certificate replay, T=.9999."""

import json
import sys
from fractions import Fraction as Q
from itertools import permutations
from math import isqrt
from pathlib import Path
from time import process_time

import numpy as np
from points import ROOT, exact

# isort: split
from cells import Vec, det, parity, vertices
from contact import inv, mul, transpose

if not __debug__:
    raise RuntimeError("run with assertions")


def root(x: Q, up: bool = True) -> Q:
    scale = 10**14
    return Q(isqrt(int(x * scale * scale)) + int(up), scale)


def transfer(
    q: list[int],
    w: int,
    m: int,
    move: int,
    centres: list[Vec],
    caps: list[int],
    frame: list[list[int]],
) -> None:
    assert all(type(v) is int for v in [w, m, move, *caps])
    assert m > 2 * w > 0 and move in (0, 1) and len(caps) == 2
    g, lam, r = exact(q)
    # PGP >= m P, verified with a rank-one term restoring definiteness.
    u2 = sum(map(sum, g)) / 25
    a = [sum(row) / 5 for row in g]
    inv(
        [
            [
                g[i][j] - a[i] - a[j] + u2 + 1 - Q(m, 10**6) * (int(i == j) - Q(1, 5))
                for i in range(5)
            ]
            for j in range(5)
        ],
        positive=True,
    )
    # High-precision approximate realization, corrected by a common square root.
    assert len(frame) == len(centres) == 5
    assert all(len(row) == 4 and all(type(x) is int for x in row) for row in [*frame, *centres])
    y = [[Q(t, 10**13) for t in row] for row in frame]
    v = inv(y[:4])
    b = mul(mul(v, [row[:4] for row in g[:4]]), transpose(v))
    assert max(sum(abs(t - int(i == j)) for j, t in enumerate(row)) for i, row in enumerate(b)) < Q(
        1, 10**9
    )
    corr = y[:4] + [mul([[-t / lam[4] for t in lam[:4]]], y[:4])[0]]
    for x, p in zip(corr, centres, strict=True):
        assert sum(t * t for t in x) < 1
        assert root(sum((t - Q(z, 100000)) ** 2 for t, z in zip(x, p, strict=True))) + Q(
            1, 10**9
        ) <= Q(1, 100000)
    error = Q(w, 10**6)
    sigma = root(Q(m, 10**6), False)
    tau = root(Q(m - 2 * w, 10**6), False)
    diff = 2 * error / (sigma + tau)
    site = root(Q(4, 5)) * diff + Q(1, 100000)
    drift = (3 * error / 4 + root(u2) * diff) / tau
    bound = root(r + 2 * error / 5)
    R, C = map(lambda x: Q(x, 10**6), caps)
    if move:
        assert (bound + drift) ** 2 <= R and (1 + site) ** 2 - r + 2 * bound / 100000 <= C
    else:
        assert r + 2 * error / 5 <= R and 1 - r + 2 * error / 5 + 2 * bound * (site + drift) <= C


def check(raw: str) -> None:
    start = process_time()
    tag, q, w, m, move, p, c, vec, table, frame = json.loads(raw)
    centres = list(map(tuple, p))
    transfer(q, w, m, move, centres, c, frame)
    assert len(vec) == 30 and all(len(row) == 4 and all(type(x) is int for x in row) for row in vec)
    group: list[set[Vec]] = [set() for _ in range(5)]
    orientation = 0
    count = 0
    for perm, items in zip(permutations(range(5)), table, strict=True):
        flag = [tuple(vec[sum(1 << j for j in perm[:k]) - 1]) for k in range(1, 5)]
        d = parity(perm) * det(flag)
        if not orientation:
            orientation = d
        assert d * orientation > 0
        z = vertices(flag, centres, c, items)
        group[perm[0]].update(z)
        count += len(z)
    max2 = 0
    for pts in group:
        assert max(abs(t) for v in pts for t in v) < 10**6
        x = np.array(sorted(pts), dtype=np.int64)
        n = (x * x).sum(1)
        max2 = max(max2, int((n[:, None] + n - 2 * x @ x.T).max()))
    assert max2 <= (99990 - 4) ** 2, (tag, max2)
    print(tag, w, count, max2, round(process_time() - start, 3), "PASS", flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted((ROOT / "cert").glob("*.json")):
        check(Path(f).read_text())
