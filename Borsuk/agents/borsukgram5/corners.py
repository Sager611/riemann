"""Independent exact replay via 1024 edge vertices and ambient Cramer intersections."""

import json
from fractions import Fraction as R
from itertools import combinations, product
from math import isqrt

from points import ROOT

# isort: split
from cramer import solve

Vec = tuple[int, ...]
if not __debug__:
    raise RuntimeError("run with assertions")


def top(z: R) -> R:
    k = 1 << 55
    return R(1 + isqrt(z.numerator * k * k // z.denominator), k)


def certify(blocks: list[str]) -> None:
    assert len(blocks) == 6
    # Lower & upper eigenvalues of H, endpoints checked after cross multiplication.
    a, b = R(14, 25), R(781, 1000)
    assert a * a <= R(314, 1000) and b * b >= R(6085, 10000)
    eps = (a + b) / 8 - a * b / (2 * (a + b))
    alpha = a * b / (a + b) + eps
    rows = []
    for block in blocks:
        (n, w, t), cap = json.loads(block)
        assert len(w) == len(n) == 5 and sum(n) == 0 and min(w) >= 0 and sum(w) > 0 and t > 0
        assert all(type(u) is int for u in [*n, *w, t, cap])
        scale = sum(w)
        W = [R(v, scale) for v in w]
        norm = top(R(sum(x * x for x in n)))
        amount = norm * eps * top(sum(y * y for y in W) - R(1, 5))
        base = alpha * sum(u * v for u, v in zip(n, W, strict=True))
        rhs = R(cap, 10**7)
        T = R(t, 1000)
        # Clear all denominators for the matrix-dependent quantities.
        for digits in product((845, 1000), repeat=10):
            D = [[0] * 5 for _ in range(5)]
            for (i, j), val in zip(combinations(range(5), 2), digits, strict=True):
                D[i][j] = D[j][i] = val
            sig = [sum(x * y for x, y in zip(row, n, strict=True)) for row in D]
            av = sum(sig)
            bilinear = sum(s * (5 * x - scale) for s, x in zip(sig, w, strict=True))
            var = sum(
                w[j] * sum(x * y for x, y in zip(row, w, strict=True)) for j, row in enumerate(D)
            )
            upper = (
                base
                - R(bilinear, 10000 * scale) / (a + b)
                - R(3 * av, 40000)
                + amount
                + norm * (1 + T * T - R(var, 2000 * scale * scale)) / (2 * T)
            )
            assert upper <= rhs
        rows.append((tuple(n), rhs))
    # Solve every four-plane system in unscaled adjacent gaps.
    assert any(n == (1, 1, 1, 1, -4) and h < 4 for n, h in rows)
    cuts = [tuple(-int(i == j) for j in range(4)) + (0,) for i in range(4)]
    for n, h in rows:
        cuts.append(tuple(h.denominator * sum(n[:j]) for j in range(1, 5)) + (h.numerator,))
    verts: set[Vec] = set()
    solve(cuts, verts)
    pts = []
    for p in verts:
        coords = [sum(p[i:4]) for i in range(5)]
        assert all(x >= 0 for x in p[:4]) and p[4] > 0
        pts.append([R(5 * v - sum(coords), 5 * p[4]) for v in coords])
    worst = max(sum((p[i] - q[-i]) ** 2 for i in range(5)) for p, q in product(pts, repeat=2))
    assert worst * 10**8 <= 9999**2
    print("PASS: 1024 corners;", len(pts), "vertices; max D²", round(float(worst), 10))


if __name__ == "__main__":
    certify([f.read_text() for f in sorted((ROOT / "supports").glob("*.json"))])
