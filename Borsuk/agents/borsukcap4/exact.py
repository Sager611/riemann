"""Independent exact proof of strict blockers for a continuum of slopes."""

import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**12
Vec = tuple[Q, ...]
Z = Q()
CONTACTS = [
    tuple(Q(v, 3) for v in x)
    for x in ((1, 1, 1, 0), (1, -1, -1, 0), (-1, 1, -1, 0), (-1, -1, 1, 0))
]
if not __debug__:
    raise RuntimeError("use assertions")


def dot(u: Vec, v: Vec) -> Q:
    return sum((a * b for a, b in zip(u, v, strict=True)), Z)


def diff(u: Vec, v: Vec) -> Vec:
    return tuple(a - b for a, b in zip(u, v, strict=True))


def dist(u: Vec, v: Vec) -> Q:
    w = diff(u, v)
    return dot(w, w)


def pair(row: list[int]) -> tuple[Vec, Vec]:
    assert len(row) == 9 and all(type(x) is int for x in row)
    # Centre and a stereographic unit difference.
    a = tuple(Q(x, SCALE) for x in row[:4])
    h = tuple(Q(x, SCALE) for x in row[4:7])
    h2 = dot(h, h)
    d = [2 * x / (1 + h2) for x in h]
    k, sign = row[-2:]
    assert k in range(4) and abs(sign) == 1
    d.insert(k, sign * (1 - h2) / (1 + h2))
    return tuple(x + y / 2 for x, y in zip(a, d, strict=True)), tuple(
        x - y / 2 for x, y in zip(a, d, strict=True)
    )


def verify(path: Path) -> tuple[Q, Q | None]:
    width, rows, labels = json.loads(path.read_text())
    points = [p for row in rows for p in pair(row)]
    lo, hi = Q(width[0]), Q(width[1]) if width[1] != "inf" else None
    assert lo >= 0 and (hi is None or lo <= hi)
    assert len(labels) == 2
    assert all(dot(p, p) < Q(1, 3) for p in points)
    assert all(dist(x, y) <= 1 for x, y in combinations(CONTACTS + points, 2))
    assert all(dist(x, y) == 1 for x, y in zip(points[::2], points[1::2], strict=True))
    gap = Q(100)
    for sign, (indices, coeffs) in zip((1, -1), labels, strict=True):
        assert len(indices) == 5 and len(coeffs) == 5
        a, b, c, u, v = (Q(t, SCALE) for t in coeffs)
        for i, j in enumerate(indices):
            assert 0 <= j < len(rows)
            for x in pair(rows[j]):
                y = [dot(p, x) + w for p, w in zip(CONTACTS, [Z, a, b, c], strict=True)]
                for rate, bias in ((lo, u), (hi, v)):
                    if rate is None:
                        scores = [Z] * 4 + [sign * x[3] + bias]
                        rivals = [k for k in range(5) if k != i and (i == 4 or k == 4)]
                    else:
                        scores = y + [rate * sign * x[3] + bias]
                        rivals = [k for k in range(5) if k != i]
                    gap = min(gap, min(scores[i] - scores[k] for k in rivals))
    assert gap > 0, (path, gap)
    print(path.name, width, len(points) + 4, "strict gap >", int(gap * 10**13) / 1e13, flush=True)
    return lo, hi


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted(ROOT.glob("blocker*.json")):
        verify(Path(f))
