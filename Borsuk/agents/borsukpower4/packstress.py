"""Dual packing: diagrams with disjoint long monochromatic pairs."""

import json

import numpy as np

from fit import sat_init, solve
from hard import ROOT, colour, geometry, sq
from pack import propose


def run(k: str, row: list):
    x, edges = geometry(row)
    mat = np.array(x, float)
    t = sq(x[row[2]], x[row[3]])
    long = [(i, j) for d, i, j in edges if d >= t]
    forbidden = set()
    used = []
    n = len(mat)
    rng = np.random.default_rng(16)
    for it in range(120):
        # Greedily grow forbidden edges to an inclusion-maximal separable response.
        mask = np.zeros((n, n), np.int64)
        remaining = []
        for i, j in long:
            if (i, j) in forbidden:
                mask[i, j] = mask[j, i] = 1
            else:
                remaining.append((i, j))
        rng.shuffle(remaining)
        order = sorted(remaining, key=lambda p: (p[0] >= int(k) and p[1] >= int(k)), reverse=True)
        lo = 0
        hi = len(order)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            d = mask.copy()
            for a, b in order[:mid]:
                d[a, b] = d[b, a] = 1
            with sat_init(d, 0) as sat:
                y = solve(sat, n, 100000)
            if y is None:
                hi = mid
            else:
                lo = mid
        candidate = None
        for j in [lo, lo - 1, lo - 3, int(lo * 0.9), 0]:
            if j < 0:
                continue
            w = propose(mat, sorted(forbidden) + order[:j], it + 1, steps=40)
            if w is not None:
                lab = colour(x, w)
                bad = {(i, j) for i, j in long if lab[i] == lab[j]}
                if not bad or bad & forbidden:
                    raise RuntimeError("invalid")
                candidate = (w, bad)
                break
        if not candidate:
            break
        w, bad = candidate
        used.append(w)
        forbidden |= bad
        print(k, it + 1, len(bad), len(forbidden), flush=True)
        if len(used) >= 45:
            break
    return used


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    for k, row in data.items():
        w = run(k, row)
        (ROOT / f"packing{k}.json").write_text(json.dumps(w, separators=(",", ":")) + "\n")
