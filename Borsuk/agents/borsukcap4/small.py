"""Compress the one-owner counterexample to a unit star."""

import json

from cycles import solve
from exact import ROOT, SCALE, Q, combinations, diff, dist, dot, pair


def verify(doc):
    m, rows, centre, dirs = doc
    r = Q(m, SCALE) ** 2
    p = [tuple(Q(m, SCALE) * v for v in diff(*pair([0] * 4 + row))) for row in rows]
    c = tuple(Q(v, SCALE) for v in centre)
    x = [c] + [
        tuple(a + b for a, b in zip(c, diff(*pair([0] * 4 + row)), strict=True)) for row in dirs
    ]
    assert len(p) == 4 and len(x) == 3
    assert min(solve(p)) > 0 and Q(".31675") < r < Q(".363")
    assert all(v[-1] == 0 and dot(v, v) == r for v in p)
    assert all(dot(v, v) < r for v in x)
    assert all(dist(u, v) <= 1 for u, v in combinations(p + x, 2))
    assert all(dist(c, v) == 1 for v in x[1:])
    assert (x[1][3] - c[3]) * (x[2][3] - c[3]) < 0
    assert all(dot(v, diff(p[0], q)) > 0 for q in p[1:] for v in x)
    print("seven PASS", list(map(lambda v: float(v[3]), x)))
    return p, x


if __name__ == "__main__":
    verify(json.loads((ROOT / "seven.json").read_text()))
