"""Freeze a high-margin strictly separated response at the graph optimum."""

import json

import numpy as np

from fit import sat_init, separate, solve
from hard import D, check, floor, geometry
from seed import ROOT, WORK, A, IntArray, crux


def represent(x: A, y: IntArray, central: bool = False):
    w, _s, margin = separate(np.c_[x, np.ones(len(x))], y, central)
    if w is None or margin < 1.0e-8:
        return None
    h = np.rint(w * 10**10).astype(np.int64)
    return h.tolist()


def propose(mat: A, edges: list[tuple[int, int]], seed: int, steps: int = 60):
    n = len(mat)
    rng = np.random.default_rng(seed)
    d = np.zeros((n, n), np.int64)
    for i, j in edges:
        d[i, j] = d[j, i] = 1
    order = rng.permutation(n)
    with sat_init(d[np.ix_(order, order)], 0) as sat:
        for _ in range(steps):
            z = solve(sat, n, 50000)
            if z is None:
                return None
            y = z[np.argsort(order)]
            w, s, margin = separate(np.c_[mat, np.ones(n)], y)
            if w is not None and margin > 1.0e-8:
                return np.rint(w * 10**10).astype(np.int64).tolist()
            if s is not None and len(s):
                sat.add_clause(
                    list({-5 * int(np.flatnonzero(order == i)[0]) - int(c) - 1 for i, c, j in s})
                )
            else:
                sat.add_clause([-5 * i - int(c) - 1 for i, c in enumerate(z)])
    return None


def make(k: int):
    data = np.load(WORK / f"north{k}.npz")
    p = crux(k)[:k]
    row = [
        [[[v.numerator, v.denominator] for v in q] for q in p],
        np.rint(D * (1 - 2.0e-11) * data["x"][k:]).astype(np.int64).tolist(),
    ]
    x, edges = geometry(row)
    mat = np.array(x, float)
    lo, hi = 0, len(edges)
    while hi - lo > 1:
        j = (hi + lo) // 2
        n = len(mat)
        d = np.zeros((n, n), np.int64)
        for _, a, b in edges[:j]:
            d[a, b] = d[b, a] = 1
        with sat_init(d, 0) as sat:
            lab = solve(sat, n, 200000)
        if lab is None:
            hi = j
        else:
            lo = j
    opt, i, j = edges[lo]
    graph = [(a, b) for d, a, b in edges if d > opt]
    print("candidate", k, lo, floor(opt), flush=True)
    w = propose(mat, graph, 16)
    assert w is not None
    row += [i, j, w]
    check(row)
    return row


if __name__ == "__main__":
    out = {k: make(k) for k in (4, 5)}
    (ROOT / "hard.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
