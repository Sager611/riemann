"""Exact replay: conditional moments, homogeneous clipping and vertex products."""

import json
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt, lcm
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

V = tuple[int, ...]
Cell = list[list[int]]
Matrix = NDArray[np.int64]
L, U, K = map(F, ("0.3659", "0.36635", "0.36384"))
G = 1 - 2 * L
SCALE = 10**8
GRID = 10**5
J = ((3, 2, 1, 0), (2, 4, 2, 0), (1, 2, 3, 0), (0, 0, 0, 4))
if not __debug__:
    raise RuntimeError("run without -O")


def root(x: F, up: bool = True) -> F:
    assert x >= 0
    q = 10**14
    return F(isqrt(int(x * q * q)) + int(up), q)


def moments() -> list[tuple[int, list[V], V]]:
    # 4P, 4X, 12w. Products have row 1-norm <= 6^6 before
    # summation over <=720 words; subsequent factors <10000.
    p = 4 * np.eye(4, dtype=np.int64) - 1
    X = p.cumsum(axis=0)[:3]
    w = np.array([[0, 0, 0, 12], [0, 0, 6, 6], [0, 4, 4, 4]], dtype=np.int64)
    E = np.zeros((7, 4, 4), dtype=np.int64)
    for t, (i, j) in enumerate(combinations(range(4), 2)):
        E[t, i, j] = E[t, j, i] = 1
    prev: dict[V, tuple[int, Matrix]] = {(): (1, np.eye(4, dtype=np.int64)[None])}
    result: list[tuple[int, list[V], V]] = []
    for m in range(1, 7):
        curr: dict[V, tuple[int, Matrix]] = {}
        for indices in combinations_with_replacement(range(7), m):
            raw = np.zeros((m, 4, 4), dtype=np.int64)
            count = 0
            for i, t in enumerate(indices):
                if i and t == indices[i - 1]:
                    continue
                number, mats = prev[indices[:i] + indices[i + 1 :]]
                count += number
                raw += E[t] @ mats
            mat = p @ raw
            curr[indices] = (count, np.concatenate((np.eye(4, dtype=np.int64)[None] * count, mat)))
            if m == 6:
                scaled = w[None] + (6 * np.arange(1, 7) - 3)[:, None, None]
                coeff = (scaled @ mat.transpose(0, 2, 1) @ X.T).reshape(6, 9).T
                result.append(
                    (
                        count,
                        [tuple(map(int, v)) for v in coeff],
                        tuple(map(int, raw.sum(axis=(1, 2)))),
                    )
                )
        prev = curr
    assert len(result) == 924 and sum(a for a, _, _ in result) == 7**6
    assert all(720 % m == 0 for m, _, _ in result)
    return result


def dot(x: V, y: V) -> int:
    return sum(a * b for a, b in zip(x, y, strict=True))


def linear(f: list[int], p: list[F]) -> None:
    assert len(f) == len(p) == 5
    assert all(v <= w * SCALE for v, w in zip(f[:3], p[:3], strict=True))
    assert F(f[4], SCALE) + abs(F(f[3], SCALE) - p[3]) <= p[4]


def frame(cell: Cell, table: list[tuple[int, list[V], V]]) -> None:
    a, b = (F(t, 10**6) for t in cell[0][:2])
    u = min(U, K + b * b)
    S = L - b * b if a else K
    D = F(3, 8) - S
    s = 16 * D / (1 - 8 * D)
    n = min(s, G * (1 + root(u) / a) - 1) if a else s
    assert 0 < n <= s < 1
    rem = 1 - root(1 - n, False)
    inv = 1 / root(1 - n, False)
    c = F(1)
    cs: list[F] = []
    ds: list[F] = []
    for i in range(1, 7):
        c *= F(3 - 2 * i, 2 * i)
        rem -= abs(c) * n**i
        inv -= abs(c) * 2 * i * n ** (i - 1)
        cs.append(c * s**i / (48 * 4**i))
        ds.append((-1) ** (i + 1) * s**i / (32 * 4 ** (i - 1)))
    assert min(rem, inv) >= 0
    den = lcm(*(t.denominator for t in cs + ds))
    A, B = (tuple(int(den * t) for t in terms) for terms in (cs, ds))
    costs = [(m, dot(B, d)) for m, _, d in table]
    assert len(cell[1]) == 9 and min(cell[1]) >= 0
    for k in range(1, 4):
        row: list[F] = []
        for j in range(1, 4):
            q = 3 * (k - 1) + j - 1
            r = cell[1][q]
            peak = max(
                (2 * dot(A, v[q]) - r * z) * (720 // m)
                for (_, v, _), (m, z) in zip(table, costs, strict=True)
            )
            e = root(F(j * (4 - j), 4)) * (root(F(1, k) - F(1, 4)) * rem + n * inv / 4)
            loss = F(peak, 1440 * den) + F(r, 2) * (D + n**7 / (32 * (1 - n))) + e
            safe = F(j, 4) - F(max(0, k + j - 4), k) - loss
            row.append(safe * root(F(2), safe < 0))
        linear(cell[k + 1], row + [F(0), S - 1])
    if not a:
        return
    mu = min(F(1, 5), G / 2 + b * b / (G + 2 * b * b))
    H = a * (1 / mu - 1)
    Y = root(u - H * H)
    Z = min(
        root(F(3, 4)) * Y,
        (G / mu - 1) / (4 * root(F(2), False)) + root(F(3, 4)) * Y * (1 - root(1 - n, False)),
    )
    assert 2 * U + U * root(4 * U / 3) / root(F(2), False) < 1
    error = F(76, 100) * (b - a)
    linear(cell[5], [F(0)] * 3 + [-a - b, -min(u - a * a, K) - error])
    linear(
        cell[6],
        [-root(F(3)) * Y, -2 * Y, -2 * Z, -2 * H - a - b, L - 1 + a * a + 2 * H * a - error],
    )


def point(x: V) -> V:
    divisor = gcd(*x)
    assert x[4] > 0
    return tuple(t // divisor for t in x)


def clip(vertices: dict[V, int], plane: V, mask: int) -> dict[V, int]:
    left: list[tuple[V, int, int]] = []
    right: list[tuple[V, int, int]] = []
    result: dict[V, int] = {}
    for x, m in vertices.items():
        d = dot(x, plane)
        if d <= 0:
            result[x] = m if d else m | mask
        if d:
            (left if d < 0 else right).append((x, m, d))
    for x, m, d in left:
        for y, n, e in right:
            joint = m & n
            if joint.bit_count() >= 3:
                v = point(tuple(e * i - d * j for i, j in zip(x, y, strict=True)))
                result[v] = joint | mask
    assert result
    return result


def replay(cell: Cell, k: int) -> int:
    a, _, x, y, z, t = cell[0]
    vertices: dict[V, int] = {}
    for mask in range(16):
        lo = -8 if a else -5
        v = tuple(10 if mask >> i & 1 else (lo if i == 3 else 0) for i in range(4)) + (10,)
        vertices[v] = mask | ((15 - mask) << 4)
    vertices = clip(vertices, tuple((1 - 2 * k) * i for i in (x, y, z, -SCALE, t)), 256)
    cuts = cell[-2 + k]
    assert len(cuts) % 5 == 0
    for i in range(0, len(cuts), 5):
        h = cuts[i]
        assert 0 <= h < len(cell) - 4
        f = cell[h + 2]
        u = tuple(cuts[i + 1 : i + 5])
        Ju = tuple(dot(v, u) for v in J)
        plane = tuple(
            4 * GRID**2 * c + 2 * GRID * SCALE * d for c, d in zip(f[:4], Ju, strict=True)
        )
        plane += (4 * GRID**2 * f[4] - SCALE * dot(u, Ju),)
        vertices = clip(vertices, plane, 1 << (9 + i // 5))
    coords = [
        (3 * x + 2 * y + z, -x + 2 * y + z, -x - 2 * y + z, -x - 2 * y - 3 * z, 4 * t, 4 * d)
        for x, y, z, t, d in vertices
    ]
    opposite = [(a, d, c, b, t, e) if k else (d, c, b, a, t, e) for a, b, c, d, t, e in coords]
    for i, (p, q, r, s, t, e) in enumerate(coords):
        for x, y, z, w, v, h in opposite[i:]:
            sq = (
                (p * h - x * e) ** 2
                + (q * h - y * e) ** 2
                + (r * h - z * e) ** 2
                + (s * h - w * e) ** 2
                + (t * h - v * e) ** 2
            )
            assert sq * 10**10 <= (99999 * e * h) ** 2
    return len(vertices)


def check(data: list[Cell]) -> None:
    assert data[0][0][:2] == [0, 0] and len(data) > 1
    edge = data[1][0][0]
    assert edge > 0 and F(edge, 10**6) ** 2 <= L - K
    table = moments()
    counts: list[int] = []
    for i, cell in enumerate(data):
        assert all(type(v) is int for row in cell for v in row)
        a, b = cell[0][:2]
        assert len(cell) == (9 if i else 7)
        if i:
            assert edge == a < b <= 152000
            edge = b
        frame(cell, table)
        counts.extend(replay(cell, k) for k in (0, 1))
    assert 16 * F(edge, 10**6) ** 2 >= U
    print("PASS:", len(data), "rows;", sum(counts), "vertices; diameter <= 0.99999")


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("cells.json").read_text()))
