"""First exact check. Unbounded integers and rational roots only."""

import json
import sys
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
from time import process_time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
import check as old
import mixed

Vec = tuple[int, ...]
Data = list[list[int]]
U = 10**8
M = 10**6
if not __debug__:
    raise RuntimeError("run with assertions")


def vertices(c: Data, k: int, i: int, cap: int) -> list[Vec]:
    v = {}
    for x in product((0, 1), repeat=4):
        # z1,z2,z3 in [0,1], tau in [-1/2,1].
        p = old.point(tuple(2 * y for y in x[:3]) + (3 * x[3] - 1, 2))
        v[p] = sum(1 << (2 * j + y) for j, y in enumerate(x))
    theta = c[5 + i]
    planes = [tuple((1 - 2 * k) * y for y in [*theta[:3], -U, theta[3]])]
    if cap:
        planes.extend(mixed.circle())
    planes.extend(tuple(row[3:]) for row in c[10:])
    for j in range(0, len(c[9]), 5):
        h = c[9][j]
        assert 0 <= h < 3
        f = c[2 + h]
        x = tuple(c[9][j + 1 : j + 5])
        t = tuple(old.dot(v, x) for v in old.J)
        planes.append(
            tuple(40000 * y + 2 * M * z for y, z in zip(f[:4], t, strict=True))
            + (40000 * f[4] - old.dot(x, t),),
        )
    for j, plane in enumerate(dict.fromkeys(planes), 8):
        v = old.clip(v, plane, 1 << j)
        assert len(v) < 1200, (k, i, cap, j, len(v))
    return [
        (3 * x + 2 * y + z, -x + 2 * y + z, -x - 2 * y + z, -x - 2 * y - 3 * z, 4 * t, 4 * d)
        for x, y, z, t, d in v
    ]


def validate(c: Data) -> None:
    assert len(c) >= 10 and all(type(z) is int for row in c for z in row)
    assert list(map(len, c[:9])) == [4, 9, 5, 5, 5, 4, 4, 4, 4] and len(c[9]) % 5 == 0
    S, a, b, T = [Q(x, M) for x in c[0]]
    assert Q(".357") <= S < Q(".36384") and 0 < T <= Q(".9998")
    assert a == b == 0
    assert all(row[3] == 0 for row in c[2:5])
    table = old.moments()
    old.K = S
    old.frame([[0, 0], *c[1:]], table)
    mixed.verify(c, S, table)
    mx = Q(0)
    count = 0
    for k in (0, 1):
        pts = []
        for i in range(4):
            pieces = (1,) if k and i != 3 else (0,)
            block = set(v for cap in pieces for v in vertices(c, k, i, cap))
            pts.append(sorted(block))
            count += len(block)
        for i, j in product(range(4), repeat=2):
            if i > j or (k and (i == 0) != (j == 0)):
                continue
            # Map the first ordered tuple to the order of the second, matching
            # the privileged position, reversing all free axes.
            perm = max(p for p in permutations(range(4)) if p[j] == i and (not k or p[0] == 0))
            for x in pts[i]:
                z = tuple(x[h] for h in perm) + (x[4],)
                for y in pts[j]:
                    num = sum((q * y[5] - r * x[5]) ** 2 for q, r in zip(z, y[:5], strict=True))
                    den = (x[5] * y[5]) ** 2
                    if num * mx.denominator > den * mx.numerator:
                        mx = Q(num, den)
    assert mx <= T * T, (round(float(mx), 10), float(T * T))
    print(c[0], count, "points, max D²", round(float(mx), 12), "PASS", flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:] or sorted(ROOT.glob("rule*.json")):
        start = process_time()
        validate(json.loads(Path(name).read_text()))
        print("seconds", round(process_time() - start, 2))
