"""Second check: explicit simplex edges, alignment residual and Cartesian vertices."""

import json
import sys
from fractions import Fraction as R
from itertools import permutations
from math import isqrt, prod
from pathlib import Path
from time import process_time

import numpy as np
from points import ROOT

# isort: split
from cramer import Vec, directions, inner, solve

if not __debug__:
    raise RuntimeError("run with assertions")


def parity(x: tuple[int, ...]) -> int:
    return (-1) ** sum(a > b for i, a in enumerate(x) for b in x[i + 1 :])


def det(a: list[list[int]]) -> int:
    return sum(
        parity(p) * prod(a[i][j] for i, j in enumerate(p)) for p in permutations(range(len(a)))
    )


def pd(a: list[list[int]]) -> None:
    for k in range(1, len(a) + 1):
        assert det([row[:k] for row in a[:k]]) > 0


def above(t: R) -> R:
    n = 2**45
    return R(1 + isqrt((t * n * n).numerator // (t * n * n).denominator), n)


def data(
    distance: list[int],
    w: int,
    m: int,
    move: int,
    p: list[Vec],
    caps: list[int],
    y: list[list[int]],
) -> None:
    assert all(type(z) is int for z in [w, m, move, *distance, *caps]) and len(caps) == 2
    assert min(distance) > 0 and max(distance) <= 10**8 and len(distance) == 10
    assert 0 < 2 * w < m and move in (0, 1)
    d = [[0] * 5 for _ in range(5)]
    values = iter(distance)
    for i in range(5):
        for j in range(i + 1, 5):
            d[i][j] = d[j][i] = next(values)
    # Twice the edge Gram at vertex five. Recover the circumcentre by Cramer.
    e = [[d[i][4] + d[j][4] - d[i][j] for j in range(4)] for i in range(4)]
    pd([[e[i][j] - 200 * m * (1 + int(i == j)) for j in range(4)] for i in range(4)])
    den = det(e)
    weights = [
        det([[d[i][4] if j == k else e[i][j] for j in range(4)] for i in range(4)])
        for k in range(4)
    ]
    assert min(weights) > 0 and sum(weights) < den
    r = R(sum(d[j][4] * t for j, t in enumerate(weights)), 2 * 10**8 * den)
    mean = r - R(sum(distance), 25 * 10**8)
    assert len(y) == len(p) == 5
    assert all(len(row) == 4 and all(type(z) is int for z in row) for row in [*y, *p])
    # Procrustes bound for the stored frame vs exact circumcentric sites.
    pd(
        [
            [sum(row[i] * row[j] for row in y) - 10**23 * int(i == j) for j in range(4)]
            for i in range(4)
        ]
    )
    err = sum(
        (R(inner(u, v), 10**26) - r + R(d[i][j], 2 * 10**8)) ** 2
        for i, u in enumerate(y)
        for j, v in enumerate(y)
    )
    for u, v in zip(y, p, strict=True):
        radius = R(sum((a - 10**8 * b) ** 2 for a, b in zip(u, v, strict=True)), 10**26)
        assert above(radius) + above(2000 * err) < R(1, 10**5)
    b = R(w, 10**6)
    sigma = 1 / above(R(10**6, m))
    tau = 1 / above(R(10**6, m - 2 * w))
    delta = 2 * b / (sigma + tau)
    site = R(1, 10**5) + above(4 * delta * delta / 5)
    drift = (R(3, 4) * b + above(mean * delta * delta)) / tau
    A = r + R(2, 5) * b
    uval = A + move * (drift**2 + 2 * above(A) * drift)
    cval = (
        (1 + site) ** 2 - r + above(A) / 50000
        if move
        else 1 - r + R(2, 5) * b + 2 * above(A) * (site + drift)
    )
    assert 10**6 * uval <= caps[0] and 10**6 * cval <= caps[1]


def check(raw: str) -> None:
    start = process_time()
    tag, ds, w, m, move, centres, cap, rays, cuts, frame = json.loads(raw)
    p = list(map(tuple, centres))
    data(ds, w, m, move, p, cap, frame)
    assert (
        len(rays) == 30
        and len(cuts) == 120
        and all(len(row) == 4 and all(type(t) is int for t in row) for row in rays)
    )
    signs: dict[Vec, int] = {}
    colours: list[set[Vec]] = [set() for _ in range(5)]
    for perm, recipe in zip(permutations((1, 2, 4, 8, 16)), cuts, strict=True):
        f = [tuple(rays[sum(perm[:i]) - 1]) for i in range(1, 5)]
        inv = directions(f)
        determinant = inner(f[0], inv[0])
        assert determinant
        signs[perm] = determinant
        s = 1 if determinant > 0 else -1
        planes = [tuple(-s * y for y in row) + (0,) for row in inv]
        top = tuple(s * sum(q[j] for q in inv) for j in range(4))
        planes.append(top + (3 * abs(determinant),))
        assert inner(top, top) * cap[0] * 10000 <= 9 * determinant**2
        for line in recipe:
            assert len(line) == 5 and all(type(t) is int for t in line)
            idx = line[0]
            assert 0 <= idx <= 5
            z = tuple(line[1:])
            a = p[idx - 1] if idx else (0, 0, 0, 0)
            planes.append(
                tuple(10 * z[i] - a[i] for i in range(4))
                + (50 * inner(z, z) + 5000 * cap[min(1, idx)],)
            )
        colours[perm[0].bit_length() - 1].update(solve(list(set(planes))))
    for perm, t in signs.items():
        for i in range(4):
            q = list(perm)
            q[i], q[i + 1] = q[i + 1], q[i]
            assert t * signs[tuple(q)] < 0
    worst = 0
    for v in colours:
        assert max(abs(x) for q in v for x in q) < 10**7
        pts = np.array(list(v), dtype=np.int64)
        for i in range(0, len(v), 60):
            delta = pts[i : i + 60, None, :] - pts
            worst = max(worst, int((delta * delta).sum(axis=2).max()))
    assert worst <= (999900 - 2) ** 2
    print(tag, w, worst, round(process_time() - start, 3), "PASS", flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted((ROOT / "cert").glob("*.json")):
        check(Path(f).read_text())
