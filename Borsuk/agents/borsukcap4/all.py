"""Exact all-slope refutation using only rational arithmetic."""

import json
from pathlib import Path

from exact import ROOT, SCALE, Q, Vec, Z, combinations, diff, dist, dot, pair


def det(m: list[list[Q]]) -> Q:
    if len(m) == 1:
        return m[0][0]
    return sum(
        (
            (-1) ** j * t * det([row[:j] + row[j + 1 :] for row in m[1:]])
            for j, t in enumerate(m[0])
        ),
        Z,
    )


def decode(file: Path) -> tuple[list[Vec], list[Vec], list[int], list[list[int]]]:
    num, contacts, rows, ids, offsets = json.loads(file.read_text())
    R = Q(num, SCALE)
    assert Q(".31675") < R * R < Q(".363")
    p = [tuple(R * t for t in diff(*pair([0] * 4 + row))) for row in contacts]
    x = [pt for row in rows for pt in pair(row)]
    assert len(p) == 4 and len(x) == 36 and len(ids) == 20 and len(offsets) == 4
    assert all(v[-1] == 0 and dot(v, v) == R * R for v in p)
    assert all(dot(v, v) < R * R for v in x)
    assert all(dist(u, v) <= 1 for u, v in combinations(p + x, 2))
    assert all(dist(u, v) == 1 for u, v in zip(x[::2], x[1::2], strict=True))
    m = [list(v[:3]) + [Q(1)] for v in p]
    weights = [
        (-1) ** (3 + i) * det([row[:-1] for j, row in enumerate(m) if j != i]) / det(m)
        for i in range(4)
    ]
    assert min(weights) > 0 and sum(weights) == 1
    assert all(sum(a * v[j] for a, v in zip(weights, p, strict=True)) == 0 for j in range(4))
    return p, x, ids, offsets


def verify(file: Path) -> None:
    p, x, ids, offsets = decode(file)
    gap = Q(5)
    for h in range(4):
        sign = (-1) ** h
        assert len(offsets[h]) == 5
        a, b, c, u, v = (Q(t, SCALE) for t in offsets[h])
        for i, j in enumerate(ids[5 * h : 5 * h + 5]):
            assert 0 <= j < 18
            for z in x[2 * j : 2 * j + 2]:
                contact = [dot(t, z) + w for t, w in zip(p, [Z, a, b, c], strict=True)]
                for lam, offset in ((Q(4, 25), u), (Q(int(h < 2)), v)):
                    scores = [(1 - lam) * t for t in contact] + [lam * sign * z[3] + offset]
                    for k in range(5):
                        if i == k:
                            continue
                        if i < 4 and k < 4:
                            gap = min(gap, contact[i] - contact[k])
                        else:
                            gap = min(gap, scores[i] - scores[k])
    assert gap > Q(9, 10**6)
    print("PASS 40 points, r=", dot(p[0], p[0]), "minimum strict gap >", int(gap * 10**12) / 10**12)


if __name__ == "__main__":
    verify(ROOT / "all.json")
