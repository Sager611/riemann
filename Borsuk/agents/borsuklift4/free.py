"""Exact finite free five-colour threshold: direct SAT and a second combinatorial certificate."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from time import process_time

from pysat.solvers import Cadical153

from exact import ROOT, Vec, decode, sq


def lengths(x: list[Vec]) -> list[tuple[Q, int, int]]:
    return sorted([(sq(x[i], x[j]), i, j) for i, j in combinations(range(len(x)), 2)], reverse=True)


def sat(edges: list[tuple[int, int]], n: int, k: int = 5) -> list[int] | None:
    def var(i: int, c: int) -> int:
        return i * k + c + 1

    with Cadical153() as sol:
        for i in range(n):
            sol.add_clause([var(i, c) for c in range(k)])
        for i, j in edges:
            for c in range(k):
                sol.add_clause([-var(i, c), -var(j, c)])
        # In a clique all colours must be different, so permute them.
        for c, i in enumerate(greedy(edges, n)[:k]):
            sol.add_clause([var(i, c)])
        if not sol.solve():
            return None
        m = set(sol.get_model())
        return [min(c for c in range(k) if var(i, c) in m) for i in range(n)]


def greedy(edges: list[tuple[int, int]], n: int) -> list[int]:
    graph = [set() for _ in range(n)]
    for i, j in edges:
        graph[i].add(j)
        graph[j].add(i)
    longest = []
    for root in range(n):
        group = [root]
        pool = graph[root].copy()
        while pool:
            j = max(pool, key=lambda i: (len(graph[i] & pool), len(graph[i])))
            group.append(j)
            pool &= graph[j]
        if len(group) > len(longest):
            longest = group
    return longest


def optimum(x: list[Vec]) -> tuple[list[int], int, int, list[int]]:
    edges = lengths(x)
    n = len(x)
    lo, hi = 0, len(edges)
    while hi - lo > 1:
        m = (lo + hi) // 2
        if sat([(i, j) for _, i, j in edges[:m]], n):
            lo = m
        else:
            hi = m
    d, i, j = edges[lo]
    c = sat([(i, j) for a, i, j in edges if a > d], n)
    assert c is not None
    strict = [(i, j) for a, i, j in edges if a >= d]
    assert not sat(strict, n)
    clique = greedy(strict, n)
    assert all(c[i] != c[j] or a <= d for a, i, j in edges)
    return c, i, j, clique


def bound(d: Q) -> int:
    return isqrt(d.numerator * 10**14 // d.denominator)


if __name__ == "__main__":
    start = process_time()
    out = {}
    for name, row in json.loads((ROOT / "tests.json").read_text()).items():
        case = decode(row)
        x = case.p + case.x
        c, i, j, group = optimum(x)
        out[name] = [c, i, j, group]
        print(name, len(x), bound(sq(x[i], x[j])), len(group), c[:4], flush=True)
    (ROOT / "free.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print("CPU", process_time() - start)
