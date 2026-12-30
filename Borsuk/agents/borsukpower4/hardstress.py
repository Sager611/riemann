"""Sample optimum branch labels; distinguish exact classifier circuits from graph failure."""

import json
from math import lcm

import numpy as np

from circuits import kernel
from fit import sat_init, separate, solve
from hard import ROOT, colour, geometry, sq


def run(k: str, row: list):
    x, edges = geometry(row)
    opt = sq(x[row[2]], x[row[3]])
    n = len(x)
    mask = np.zeros((n, n), np.int64)
    for d, i, j in edges:
        if d > opt:
            mask[i, j] = mask[j, i] = 1
    m = lcm(*(q.denominator for v in x for q in v))
    z = np.array(x, float)
    h = [[int(m * q) for q in v] + [m] for v in x]
    seen = set()
    branches = []
    nzero = 0
    for seed in range(250):
        order = np.random.default_rng(seed).permutation(n)
        with sat_init(mask[np.ix_(order, order)], 0) as sat:
            y = solve(sat, n, 50000)
        a = y[np.argsort(order)]
        key = tuple(tuple(np.nonzero(a == c)[0].tolist()) for c in range(5))
        key = tuple(sorted(key))
        if key in seen:
            continue
        seen.add(key)
        w, s, _g = separate(np.c_[z, np.ones(n)], a)
        if w is not None:
            v = np.rint(w * 1.0e10).astype(np.int64).tolist()
            if colour(x, v) != a.tolist():
                raise RuntimeError("invalid")
            branches.append([a.tolist(), v, [], []])
        else:
            c = s.tolist()
            assert all(a[t] == i and i != j for t, i, j in c)
            rows = [
                [p * (int(i == b) - int(j == b)) for b in range(4) for p in h[t]] for t, i, j in c
            ]
            try:
                weight = kernel(rows)
            except (StopIteration, AssertionError):
                print(k, seed, "unresolved", len(rows), flush=True)
                nzero += 1
                continue
            branches.append([a.tolist(), [], c, weight])
        if sum(bool(c) for _, _, c, _ in branches) >= 20:
            break
    print(k, len(seen), len(branches), nzero, [len(c) for _, _, c, _ in branches if c], flush=True)
    return branches


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    out = {k: run(k, v) for k, v in data.items()}
    (ROOT / "hardstress.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
