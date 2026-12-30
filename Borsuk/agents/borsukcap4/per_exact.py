"""Twelve-point threshold obstruction. Exact on each sign, including threshold ties."""

import json

from cycles import solve
from exact import ROOT, SCALE, Q, combinations, diff, dist, dot, pair
from oracle import cuts


def decode():
    m, rows, pairs = json.loads((ROOT / "per.json").read_text())
    r = Q(m, SCALE) ** 2
    p = [tuple(Q(m, SCALE) * v for v in diff(*pair([0] * 4 + row))) for row in rows]
    x = [pt for row in pairs for pt in pair(row)]
    assert len(p) == 4 and len(x) == 8
    assert min(solve(p)) > 0 and Q(".31675") < r < Q(".363")
    assert all(v[-1] == 0 and dot(v, v) == r for v in p)
    assert all(dot(v, v) < r for v in x)
    assert all(dist(u, v) <= 1 for u, v in combinations(p + x, 2))
    assert all(dist(x[i], x[i + 1]) == 1 for i in range(0, len(x), 2))
    return p, x


def check() -> None:
    p, x = decode()
    for i, c in enumerate([0, 0, 1, 1, 0, 0, 0, 1]):
        assert all(dot(x[i], diff(p[c], p[j])) > 0 for j in range(4) if j != c)
    assert min(x[4][3], x[5][3]) > max(x[0][3], x[1][3])
    assert x[6][3] < min(x[0][3], x[1][3])
    assert x[7][3] < min(x[2][3], x[3][3])
    assert not cuts(p, p + x)
    print("strict obstruction", float(dot(p[0], p[0])), float(min(solve(p))))
    for i in range(8):
        if not cuts(p, p + x[:i] + x[i + 1 :]):
            print("nonminimal", i)
    print([float(v[3]) for v in x])


if __name__ == "__main__":
    check()
