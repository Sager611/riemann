"""Independent exact replay by ordered words and a walk on each final polytope."""

import json
from fractions import Fraction as R
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path

Vec = tuple[int, ...]
Cell = list[list[int]]
Word = tuple[Vec, ...]
LOW, HIGH, ANCHOR = R(3659, 10000), R(7327, 20000), R(1137, 3125)
if not __debug__:
    raise RuntimeError("assertions required")


@cache
def expand() -> list[tuple[int, Word]]:
    # Extend row vectors X^t times successive factors P E, tracking the
    # e^t E (P E)... product separately. Sum over ordered leaves.
    edges = list(combinations(range(4), 2))
    sums: dict[int, list[list[int]]] = {}
    count: dict[int, int] = {}

    def visit(code: int, rows: Word, path: Word) -> None:
        i = len(path) + 1
        if i == 7:
            if code not in sums:
                sums[code] = [[0] * 6 for _ in range(10)]
                count[code] = 0
            count[code] += 1
            total = sums[code]
            for m, terms in enumerate(path):
                for out, value in zip(total, terms, strict=True):
                    out[m] += value
            return
        projected = [tuple(4 * t - sum(y) for t in y) for y in rows]
        if i == 1:
            projected[-1] = (1, 1, 1, 1)
        for tag, (a, b) in enumerate(edges):

            def switch(y: Vec, a: int = a, b: int = b) -> Vec:
                x = [0] * 4
                x[a], x[b] = y[b], y[a]
                return tuple(x)

            nxt = tuple(map(switch, projected))
            terms = tuple(
                12 // k * sum(y[-k:]) + (6 * i - 3) * sum(y) for k in (1, 2, 3) for y in nxt[:3]
            ) + (sum(nxt[3]),)
            visit(code + 7**tag, nxt, path + (terms,))
        visit(code + 7**6, ((0,) * 4,) * 4, path + ((0,) * 10,))

    visit(0, ((3, -1, -1, -1), (2, 2, -2, -2), (1, 1, 1, -3), (0, 0, 0, 0)), ())
    assert len(sums) == 924 and sum(count.values()) == 117649
    return [(count[k], tuple(map(tuple, v))) for k, v in sums.items()]


def ceiling(x: R) -> R:
    assert x >= 0
    base = 1 << 48
    return R(1 + isqrt(x.numerator * base * base // x.denominator), base)


def horizontal(c: Cell, r: R, maximum: R) -> None:
    d = R(3, 8) - r
    mass = d / (R(1, 16) - d / 2)
    n = min(mass, maximum)
    assert 0 < n <= mass < 1
    # Coefficients and tails obtained from the two binomial polynomials.
    cf = [R(1, 2), R(-1, 8), R(1, 16), R(-5, 128), R(7, 256), R(-21, 1024)]
    p = sum(abs(v) * n**i for i, v in enumerate(cf, 1))
    w = sum(abs(v) * 2 * i * n ** (i - 1) for i, v in enumerate(cf, 1))
    a = 1 - 1 / ceiling(1 / (1 - n)) - p
    b = (ceiling(1 / (1 - n)) - w) * n / 4
    assert a >= 0 and b >= 0
    for t, beta in enumerate(c[1]):
        assert beta >= 0
        k, j = 1 + t // 3, 1 + t % 3
        h = R(beta, 2)
        err = ceiling(R(j * (4 - j), 4)) * (ceiling(R(4 - k, 4 * k)) * a + b)
        start = R(max(0, k + j - 4), k) - R(j, 4)
        rhs = c[1 + k][j - 1] * R(1, 10**8)
        # rhs <= -sqrt(2)*(start+max+tail), solve for max.
        limit = -rhs * ceiling(R(1, 2)) if rhs >= 0 else -rhs / ceiling(R(2))
        cap = limit - start - err - h * (d + n**7 / (32 * (1 - n)))
        coeff = [v * (mass / 4) ** i / 48 for i, v in enumerate(cf, 1)]
        coeff += [h * (-mass / 4) ** i / 8 for i in range(1, 7)]
        den = lcm(*(x.denominator for x in coeff), cap.denominator)
        weights = [int(x * den) for x in coeff]
        bound = int(cap * den)
        for nwords, values in expand():
            assert (
                sum(x * y for x, y in zip(weights, values[t] + values[9], strict=True))
                <= bound * nwords
            )
        assert c[1 + k][3] == 0 and c[1 + k][4] <= (r - 1) * 10**8


def certify(c: Cell) -> None:
    lo, hi = [R(x, 1000000) for x in c[0][:2]]
    if hi == 0:
        horizontal(c, ANCHOR, R(1))
        return
    g = R(1341, 5000)
    upper = min(ANCHOR + hi**2, HIGH)
    maxrow = g * (lo + ceiling(upper)) / lo - 1
    S = LOW - hi**2
    horizontal(c, S, maxrow)
    n = min(maxrow, (3 - 8 * S) / (4 * S - 1))
    # (3-8S)/(4S-1) = 16(3/8-S)/(1-8(3/8-S)).
    inv = max(R(5), 1 / (g / 2 + hi**2 / (g + 2 * hi**2)))
    m = lo * (inv - 1)
    Y = ceiling(upper - m * m)
    z = min(
        ceiling(3 * Y * Y / 4),
        (g * inv - 1) * ceiling(R(1, 32)) + ceiling(3 * Y * Y / 4) * (1 - 1 / ceiling(1 / (1 - n))),
    )
    margin = R(19, 25) * (hi - lo)
    ref = [
        [R(0)] * 3 + [-lo - hi, -min(ANCHOR, upper - lo**2) - margin],
        [
            -ceiling(3 * Y * Y),
            -2 * Y,
            -2 * z,
            -2 * m - lo - hi,
            LOW - 1 + lo**2 + 2 * m * lo - margin,
        ],
    ]
    for given, need in zip(c[5:7], ref, strict=True):
        dif = [R(t, 10**8) - x for t, x in zip(given, need, strict=True)]
        assert max(dif[:3]) <= 0 and dif[4] + abs(dif[3]) <= 0


def coordinates(x: Vec) -> Vec:
    a, b, c, t = x[:4]
    z = -a - 2 * b - 3 * c
    return z + 4 * (a + b + c), z + 4 * (b + c), z + 4 * c, z, 4 * t


def normal(u: Vec, v: Vec, w: Vec) -> Vec:
    def det(i: int, j: int, k: int) -> int:
        return (
            u[i] * (v[j] * w[k] - w[j] * v[k])
            - u[j] * (v[i] * w[k] - w[i] * v[k])
            + u[k] * (v[i] * w[j] - w[i] * v[j])
        )

    return det(1, 2, 3), -det(0, 2, 3), det(0, 1, 3), -det(0, 1, 2)


def walk(c: Cell, peripheral: int) -> int:
    a, _, p, q, r, t = c[0]
    unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    planes = [v + (-1,) for v in unit] + [tuple(-x for x in v) + (0,) for v in unit[:3]]
    planes += [(0, 0, 0, -5, -4) if a else (0, 0, 0, -2, -1)]
    planes.append(tuple((1 - 2 * peripheral) * x for x in (p, q, r, -(10**8), t)))
    recipes = c[peripheral - 2]
    assert len(recipes) % 5 == 0
    for m in range(0, len(recipes), 5):
        h = recipes[m]
        assert 0 <= h < len(c) - 4
        f = c[2 + h]
        y = coordinates(tuple(recipes[m + 1 : m + 5]))
        linear = tuple(
            1600 * f[j] + 200000 * sum(b * d for b, d in zip(coordinates(v), y, strict=True))
            for j, v in enumerate(unit)
        )
        planes.append(linear + (1600 * f[4] - sum(x * x for x in y),))

    def simplify(z: Vec) -> Vec:
        div = gcd(*z)
        assert div > 0
        return tuple(v // div for v in z)

    planes = sorted(set(map(simplify, planes)))
    pending = {simplify((0, 0, 0, t, 10**8))}
    done: set[Vec] = set()
    while pending:
        pt = pending.pop()
        done.add(pt)
        x, y, z, t, h = pt
        values = [-(a * x + b * y + c * z + d * t + e * h) for a, b, c, d, e in planes]
        assert min(values) >= 0
        tight = [p for p, v in zip(planes, values, strict=True) if not v]
        assert len(tight) >= 4
        for triple in combinations(tight, 3):
            i, j, k, dt = normal(*triple)
            if not (i or j or k or dt):
                continue
            # Every edge from a vertex is cut out by three active normals.
            orient = {
                1 if w > 0 else -1
                for u, v, r, s, _ in tight
                if (w := i * u + j * v + k * r + dt * s)
            }
            if len(orient) != 1:
                continue
            sign = -orient.pop()
            u, v, r, s = sign * i, sign * j, sign * k, sign * dt
            num, den = 1, 0
            for (A, B, C, D, _), slack in zip(planes, values, strict=True):
                rate = A * u + B * v + C * r + D * s
                if rate * num > den * slack:
                    num, den = slack, rate
            assert den > 0 and num > 0
            n = simplify(
                (
                    den * x + u * num,
                    den * y + v * num,
                    den * z + r * num,
                    den * t + s * num,
                    den * h,
                )
            )
            if n not in done:
                pending.add(n)
    pts = [coordinates(x) + (x[-1],) for x in done]
    for i, pt in enumerate(pts):
        v = pt[:peripheral] + pt[peripheral:4][::-1] + (pt[4],)
        for w in pts[: i + 1]:
            sq = sum((x * w[5] - y * pt[5]) ** 2 for x, y in zip(v, w[:5], strict=True))
            assert 10**10 * sq <= (4 * 99999 * pt[5] * w[5]) ** 2
    return len(pts)


def check(cells: list[Cell]) -> None:
    assert len(cells) > 1 and cells[0][0][:2] == [0, 0]
    end = cells[1][0][0]
    assert end**2 <= 2060000000
    total = 0
    for idx, cell in enumerate(cells):
        assert len(cell) == (9 if idx else 7)
        assert all(type(v) is int for row in cell for v in row)
        assert len(cell[1]) == 9 and all(len(r) == 5 for r in cell[2:-2])
        if idx:
            a, b = cell[0][:2]
            assert a == end and 0 < a < b <= 152000
            end = b
        certify(cell)
        for p in (0, 1):
            total += walk(cell, p)
    assert 16 * end**2 >= 366350000000
    print("PASS:", len(cells), "rows;", total, "vertices; diameter <= 0.99999")


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("cells.json").read_text()))
