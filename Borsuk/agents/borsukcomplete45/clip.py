"""Exact continuum proof A: rational clipping and all vertex pairs."""

import json
import sys
import time
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

import numpy as np

from audit_rules import apex
from core import DATA, ROOT, M, radius
from sample import read

sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
import check as geom

K = 100000
Vec = tuple[int, ...]
if not __debug__:
    raise RuntimeError("use assertions")


def validate(file: Path) -> tuple[int, int, int, Q]:
    a, b, t, w, x, cuts = json.loads(file.read_text())
    r = Q(a, b)
    assert 0 < r < Q(4, 10) and t == 9499
    assert len(cuts) == len(w) == 5 and all(len(row) == 5 for row in w)
    assert all(type(u) is int and abs(u) <= 10**8 for row in w for u in row)
    assert all(len(row) == 4 and all(type(u) is int and abs(u) < M for u in row) for row in x)
    s = read(DATA / (file.stem + ".gz"))
    assert r == radius(s.i, s.j)
    assert set(map(tuple, x)) <= set(map(tuple, s.x.tolist()))
    h = apex(np.array(w, np.int64))
    assert h < 1 + r and (1 + r - h) ** 2 > 4 * r
    worst = Q()
    count = 0
    for i, group in enumerate(cuts):
        planes = [
            tuple(v - z for v, z in zip(other, w[i], strict=True))
            for j, other in enumerate(w)
            if i != j
        ]
        for j, *normal in group:
            assert (
                type(j) is int
                and -1 <= j < len(x)
                and len(normal) == 4
                and all(type(n) is int for n in normal)
            )
            p = (0,) * 4 if j == -1 else x[j]
            bound = r if j == -1 else Q(1)
            tail = -2 * K * geom.dot(p, normal) - M * geom.dot(normal, normal)
            planes.append(
                tuple(
                    [2 * M * K * z * bound.denominator for z in normal]
                    + [tail * bound.denominator - M * K * K * bound.numerator]
                )
            )
        v = {
            tuple([16 if mask >> j & 1 else -16 for j in range(4)] + [25]): mask
            | ((15 - mask) << 4)
            for mask in range(16)
        }
        for j, plane in enumerate(dict.fromkeys(planes), 8):
            v = geom.clip(v, plane, 1 << j)
            assert len(v) < 1200
        count += len(v)
        for u, y in combinations(v, 2):
            d = sum((u[k] * y[4] - u[4] * y[k]) ** 2 for k in range(4))
            den = (u[4] * y[4]) ** 2
            if d * worst.denominator > den * worst.numerator:
                worst = Q(d, den)
    assert worst <= Q(t, 10000) ** 2, (file, float(worst))
    return len(x), sum(map(len, cuts)), count, worst


if __name__ == "__main__":
    start = time.process_time()
    for path in [ROOT / "cert" / (s + ".json") for s in sys.argv[1:]] or sorted(
        (ROOT / "cert").glob("*.json")
    ):
        n, m, v, d = validate(path)
        print(path.stem, n, m, v, round(float(d), 11), "PASS", flush=True)
    print("CPU", time.process_time() - start)
