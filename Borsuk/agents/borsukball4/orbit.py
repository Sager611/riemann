"""Orbit consistency and unrestricted SAT tests, all positions in a regular frame."""

import sys
from itertools import permutations, product
from pathlib import Path

import numpy as np
from pysat.solvers import Cadical153

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from solve import colorable as colorable

P = np.array(list(permutations(range(4))))


def axes(r):
    a = np.sqrt(r / 3)
    v = (np.eye(4) - 0.25) * 2 / np.sqrt(3)
    w = np.array([0.5, 0.5, -0.5, -0.5])
    u = np.sqrt(min(r - 0.25, 0.75 - r - a))
    q = min(np.sqrt(r - 0.25), np.sqrt(0.75) - np.sqrt(r))
    return [
        (v[0] * 0, -0.5),
        (v[0] * 0, 0.5),
        (-v[0] * q, 0.5),
        (-v[0] * q, -0.5),
        (w * 0.5, u),
        (w * 0.5, -u),
        (v[0] * np.sqrt(r), 0.0),
    ]


def extra(r, num):
    bases = []
    for a, b, c in product(range(num + 1), repeat=3):
        if a + b + c != num:
            continue
        X = np.array([a + b + c, b + c, c, 0.0])
        X -= np.mean(X)
        X /= np.linalg.norm(X)
        for t in np.linspace(-np.sqrt(r), 0.5, num * 2 + 1):
            z = -np.sqrt(4 * r / 3) * min(X)
            limit = np.sqrt(z * z + 1 - r - t * t) - z
            y = X * min(limit, np.sqrt(max(0.0, r - t * t)))
            bases.append((y, t))
    return bases


def sat(bases):
    ng = len(bases)
    sol = Cadical153()

    def var(i, c):
        return 5 * i + c + 1

    def allow(i):
        return 5 * ng + i + 1

    for i, (x, t) in enumerate(bases):
        sol.add_clause([var(i, c) for c in range(5)] + [-allow(i)])
        for j, (y, h) in enumerate(bases[: i + 1]):
            perms = P[np.sum((x - y[P]) ** 2, axis=1) + (t - h) ** 2 >= 1 - 1.0e-10]
            if len(perms):
                sol.add_clause([-var(i, 4), -var(j, 4)])
            banned = set()
            for pp in perms:
                for c, z in enumerate(pp):
                    if (c, z) not in banned:
                        sol.add_clause([-var(i, c), -var(j, int(z))])
                        banned.add((c, z))
    ids = list(range(ng))
    if sol.solve(assumptions=[allow(i) for i in ids]):
        return [min(c for c in range(5) if var(i, c) in sol.get_model()) for i in ids], None
    ids = [v - 5 * ng - 1 for v in sol.get_core()]
    for i in ids.copy():
        if i not in ids:
            continue
        if not sol.solve(assumptions=[allow(j) for j in ids if j != i]):
            ids = [v - 5 * ng - 1 for v in sol.get_core()]
    return None, sorted(ids)


if __name__ == "__main__":
    for r in [0.32, 1 / 3, 0.34, 0.35, 0.355, 0.356, 0.357, 0.36]:
        core = axes(r)
        ans, subset = sat(core)
        print(r, ans, subset)
        if ans:
            for n in (2, 3, 4):
                base = core + extra(r, n)
                ans, subset = sat(base)
                if subset:
                    print(
                        "n",
                        n,
                        subset,
                        [
                            (x.round(4).tolist(), round(t, 4))
                            for i, (x, t) in enumerate(base)
                            if i in subset
                        ],
                    )
                    break
