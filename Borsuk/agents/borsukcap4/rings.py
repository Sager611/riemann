"""Rational sphere-ring attacks with the regular r=1/3 contacts."""

import json
from itertools import product
from pathlib import Path

from exact import CONTACTS, ROOT, SCALE, Q, Vec, combinations, diff, dist, dot, pair
from finite import cases, fit, scores


def admissible(p: list[Vec], x: list[Vec]) -> bool:
    return all(dot(z, z) <= dot(p[0], p[0]) for z in x) and all(
        dist(u, v) <= 1 for u, v in combinations(x + p, 2)
    )


def ring(m: int, sign: int) -> list[Vec]:
    ans = []
    for i in range(-m, m + 1):
        # Common sphere at x=-1/2. Parametrize by a line through (1/6,1/6).
        q = Q(i, 3)
        v = -(2 + q) / (3 * (2 + q * q))
        t = Q(1, 6) + v
        h = sign * (Q(1, 6) + q * v)
        x = (-Q(1, 2), t, -t, h)
        assert dist(x, CONTACTS[0]) == dist(x, CONTACTS[1]) == 1
        ans.append(x)
    return ans


def one() -> list[Vec]:
    p = CONTACTS[0]
    out = []
    for a, b, c, d in product(range(-4, 5), repeat=4):
        if not (a > b and c >= 0 and d >= 0):
            continue
        u = (Q(a), Q(b), Q(c), Q(d))
        x0 = ring(1, 1)[0]
        t = -2 * dot(u, diff(x0, p)) / dot(u, u)
        x = tuple(z + t * v for z, v in zip(x0, u, strict=True))
        if x != x0 and x not in out and admissible(CONTACTS, out + [x]):
            assert dist(x, p) == 1
            out.append(x)
        if len(out) == 32:
            break
    return out


def ring_cases():
    vals = ring(15, 1)
    for k in range(6):
        i, j = list(combinations(range(4), 2))[k]
        rest = [index for index in range(4) if index not in (i, j)]
        perm = [i, j, *rest]
        cols = [tuple(CONTACTS[z][t] for z in range(4)) for t in range(3)]
        axes = [tuple(CONTACTS[perm[z]][t] for z in range(4)) for t in range(3)]
        mat = [[Q(9, 4) * dot(u, v) for v in cols] for u in axes]
        others = [tuple(dot(row, p[:3]) for row in mat) + (p[3],) for p in vals]
        assert all(dist(p, CONTACTS[i]) == dist(p, CONTACTS[j]) == 1 for p in others)
        assert admissible(CONTACTS, others)
        yield f"ring{k}", CONTACTS, CONTACTS + others
    v = one()
    assert len(v) > 1
    yield "one", CONTACTS, CONTACTS + v


def tilted(file: Path):
    modes, ids, rows, biases, *more = json.loads(file.read_text())
    points = [p for row in rows for p in pair(row)]
    p = CONTACTS
    if more:
        from cycles import solve

        m, sites = more
        p = [tuple(Q(m, SCALE) * z for z in diff(*pair([0] * 4 + row))) for row in sites]
        r = Q(m, SCALE) ** 2
        assert Q(".31675") < r < Q(".363") and min(solve(p)) > 0
        assert all(t[3] == 0 and dot(t, t) == r for t in p)
    assert admissible(p, points)
    assert len(modes) == len(biases) and len(ids) == len(modes) * 5
    for h, (tilt, s) in enumerate(modes):
        z = scores(p, points, tilt, Q(3 * s, 5))
        for i, k in enumerate(ids[5 * h : 5 * h + 5]):
            assert 0 <= k < len(rows)
            assert dist(points[2 * k], points[2 * k + 1]) == 1
            for y in z[2 * k : 2 * k + 2]:
                a = [t + Q(b, SCALE) for t, b in zip(y, biases[h], strict=True)]
                assert all(a[i] > a[j] for j in range(5) if i != j)
    return p, p + points


def inputs():
    yield from cases()
    yield from ring_cases()
    for path in sorted(
        [
            *ROOT.glob("tilt*-?.json"),
            *ROOT.glob("ten-?.json"),
            ROOT / "eighteen.json",
            *ROOT.glob("full*.json"),
        ]
    ):
        yield path.stem, *tilted(path)


def test() -> None:
    for name, p, x in inputs():
        assert 6 <= len(x) <= 40
        options = list(product((0, 5, 6, 7, 8), (60, -60)))
        for t in (9500, 9700, 9900, 9999, 10000):
            v = fit(p, x, Q(t, 10000), options)
            if v:
                break
        print(name, len(x), t, v, flush=True)


if __name__ == "__main__":
    test()
