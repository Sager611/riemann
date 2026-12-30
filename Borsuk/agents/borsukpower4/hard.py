"""High-precision rational certificate of affine minimum on hard four/five contact controls."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path

from pysat.solvers import Glucose42

ROOT = Path(__file__).resolve().parent
D = 10**12
Vec = tuple[Q, ...]
Z = Q()
if not __debug__:
    raise RuntimeError("use assertions")


def dot(a: Vec, b: Vec) -> Q:
    return sum((p * q for p, q in zip(a, b, strict=True)), Z)


def diff(a: Vec, b: Vec) -> Vec:
    return tuple(p - q for p, q in zip(a, b, strict=True))


def sq(a: Vec, b: Vec) -> Q:
    w = diff(a, b)
    return dot(w, w)


def weights(p: list[Vec]) -> list[Q]:
    n = len(p)
    mat = [list(v) for v in zip(*p, strict=True)][: n - 1] + [[Q(1)] * n]
    for i in range(n):
        mat[i].append(Q(int(i == n - 1)))
    for i in range(n):
        pos = next(j for j in range(i, n) if mat[j][i])
        mat[i], mat[pos] = mat[pos], mat[i]
        mat[i] = [t / mat[i][i] for t in mat[i]]
        for j in range(n):
            if j != i:
                mat[j] = [v - mat[j][i] * q for v, q in zip(mat[j], mat[i], strict=True)]
    return [v[-1] for v in mat]


def geometry(row: list) -> tuple[list[Vec], list[tuple[Q, int, int]]]:
    contacts, free = row[:2]
    p = [tuple(Q(m, n) for m, n in v) for v in contacts]
    x = p + [tuple(Q(t, D) for t in v) for v in free]
    assert len(set(x)) == len(x) and len(p) in (4, 5) and all(len(v) == 4 for v in x)
    w = weights(p)
    assert min(w) > 0 and sum(w) == 1
    assert all(sum(a * v[j] for a, v in zip(w, p, strict=True)) == 0 for j in range(4))
    r = dot(p[0], p[0])
    assert Q(".314") < r < Q(".366") and all(dot(v, v) == r for v in p)
    assert all(dot(v, v) < r for v in x[len(p) :])
    edges = sorted(
        [(sq(x[i], x[j]), i, j) for i, j in combinations(range(len(x)), 2)], reverse=True
    )
    assert edges[0][0] == 1
    return x, edges


def colour(x: list[Vec], w: list[list[int]]) -> list[int]:
    assert len(w) == 5 and all(len(v) == 5 for v in w)
    lab = []
    for z in x:
        scores = [dot(z + (Q(1),), tuple(map(Q, v))) for v in w]
        c = max(range(5), key=lambda j: scores[j])
        assert scores.count(scores[c]) == 1
        lab.append(c)
    return lab


def unsat(n: int, edges: list[tuple[int, int]]) -> bool:
    with Glucose42() as s:
        for i in range(n):
            s.add_clause([n * j + i + 1 for j in range(5)])
        for a, b in edges:
            for j in range(5):
                s.add_clause([-n * j - a - 1, -n * j - b - 1])
        return not s.solve()


def floor(d: Q) -> int:
    return isqrt(d.numerator * D * D // d.denominator)


def check(row: list) -> None:
    x, edges = geometry(row)
    u, v, sol = row[2:5]
    assert 0 <= u < v < len(x)
    opt = sq(x[u], x[v])
    long = [(i, j) for d, i, j in edges if d >= opt]
    assert unsat(len(x), long)
    lab = colour(x, sol)
    assert max(d for d, i, j in edges if lab[i] == lab[j]) == opt
    assert opt > Q(".90358") ** 2
    print(
        len(row[0]),
        len(x),
        len(long),
        floor(opt),
        [lab.count(i) for i in range(5)],
        "tight",
        [(i, j, lab[i]) for d, i, j in edges if d == opt and lab[i] == lab[j]],
        flush=True,
    )


if __name__ == "__main__":
    for key, row in json.loads((ROOT / "hard.json").read_text()).items():
        check(row)
