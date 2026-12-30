"""Second verifier. Eliminate all offsets using directed cycle inequalities."""

import json
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**12
V = tuple[F, ...]
if not __debug__:
    raise RuntimeError("use assertions")


def normal(data: list[int]) -> V:
    m, n, q, index, sign = data
    assert sign in (1, -1) and 0 <= index <= 3
    sq = m * m + n * n + q * q
    top = [2 * S * k for k in (m, n, q)]
    top.insert(index, sign * (S * S - sq))
    return tuple(F(t, S * S + sq) for t in top)


def vec(x: V, y: V) -> V:
    return tuple(a - b for a, b in zip(x, y, strict=True))


def mul(x: V, y: V) -> F:
    return sum((a * b for a, b in zip(x, y, strict=True)), F())


def norm(x: V) -> F:
    return mul(x, x)


def solve(p: list[V]) -> list[F]:
    A = [list(v) for v in zip(*p, strict=True)]
    A[-1] = [F(1)] * 4
    for i, row in enumerate(A):
        row.append(F(int(i == 3)))
    for i in range(4):
        k = max(range(i, 4), key=lambda j: abs(A[j][i]))
        A[i], A[k] = A[k], A[i]
        A[i] = [t / A[i][i] for t in A[i]]
        for j in range(4):
            if j != i:
                A[j] = [t - A[j][i] * u for t, u in zip(A[j], A[i], strict=True)]
    return [v[-1] for v in A]


def geometry(file: Path) -> tuple[list[V], list[V], list[int]]:
    R, sites, edges, index, _ = json.loads(file.read_text())
    p = [tuple(F(R, S) * t for t in normal(row)) for row in sites]
    assert len(p) == 4 and min(solve(p)) > 0
    r = norm(p[0])
    assert F(1267, 4000) < r < F(363, 1000)
    assert all(v[3] == 0 and norm(v) == r for v in p)
    pts = []
    for edge in edges:
        v = normal(edge[4:])
        u = tuple(F(t, S) for t in edge[:4])
        pts.extend(tuple(a + t * b for a, b in zip(u, v, strict=True)) for t in [F(-1, 2), F(1, 2)])
    assert len(pts) == 36 and len(index) == 20 and set(index) == set(range(18))
    assert all(norm(x) < r for x in pts)
    z = p + pts
    for i, j in combinations(range(len(z)), 2):
        assert norm(vec(z[i], z[j])) <= 1
    assert all(norm(vec(pts[j], pts[j + 1])) == 1 for j in range(0, len(pts), 2))
    return p, pts, index


def cycles():
    for k in range(2, 6):
        for c in permutations(range(5), k):
            if c[0] == min(c):
                yield c


def check(f: Path) -> None:
    p, pts, index = geometry(f)
    count = 0
    for h in range(4):
        sign = 1 if h % 2 == 0 else -1
        for direction in [F(4, 21), "infinite"] if h < 2 else [F(0), F(4, 21)]:
            axial = (F(),) * 3 + (sign * (F(1) if direction == "infinite" else direction),)
            w = ([(F(),) * 4] * 4 if direction == "infinite" else p) + [axial]
            costs = []
            for i, k in enumerate(index[5 * h : 5 * h + 5]):
                costs.append(
                    [min(mul(z, vec(w[i], w[j])) for z in pts[2 * k : 2 * k + 2]) for j in range(5)]
                )
            for c in cycles():
                gain = sum(costs[i][j] for i, j in zip(c, c[1:] + c[:1], strict=True))
                if direction == "infinite" and 4 not in c:
                    assert gain == 0
                else:
                    assert gain > 0
                count += 1
    print(count, "cycle comparisons PASS, minimum weight", float(min(solve(p))))


if __name__ == "__main__":
    check(ROOT / "all.json")
