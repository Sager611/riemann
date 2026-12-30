"""Search for diagrams making one prescribed long pair the only remaining violation."""

import json
import time

import numpy as np

from fit import sat_init, solve
from hard import ROOT, colour, geometry, sq
from pack import propose


def run(k: str, row: list):
    start = time.process_time()
    x, edges = geometry(row)
    mat = np.array(x, float)
    t = sq(x[row[2]], x[row[3]])
    long = [(i, j) for d, i, j in edges if d >= t]
    n = len(mat)
    int(k)
    single = {}
    for w in json.loads((ROOT / f"packing{k}.json").read_text()):
        lab = colour(x, w)
        bad = [(i, j) for i, j in long if lab[i] == lab[j]]
        if len(bad) == 1:
            single[bad[0]] = w
    print(k, "warm", len(single), flush=True)
    mask = np.zeros((n, n), np.int64)
    for i, j in long:
        mask[i, j] = mask[j, i] = 1
    # Prefer the tight pairs with high point-space multipliers on this core.
    data = np.load(ROOT / "work" / f"north{k}.npz")
    e = data["e"]
    lam = data["dual"][: len(e)]
    order = [tuple(map(int, e[j])) for j in np.argsort(-lam)]
    extra = [(i, j) for i, j in long if (i, j) not in set(order)]
    for cnt, (i, j) in enumerate(order + extra):
        if (i, j) in single or not mask[i, j]:
            continue
        mask[i, j] = mask[j, i] = 0
        with sat_init(mask, 0) as sat:
            y = solve(sat, n, 100000)
        mask[i, j] = mask[j, i] = 1
        if y is None:
            continue
        graph = [pair for pair in long if pair != (i, j)]
        w = propose(mat, graph, cnt + 700, steps=80)
        if w is None:
            continue
        lab = colour(x, w)
        bad = [(a, b) for a, b in long if lab[a] == lab[b]]
        assert bad == [(i, j)]
        single[i, j] = w
        if len(single) % 20 == 0:
            print(k, len(single), cnt, round(time.process_time() - start, 1), flush=True)
    print(k, "final", len(single), len({i for pair in single for i in pair}), flush=True)
    return [[i, j, w] for (i, j), w in sorted(single.items())]


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    for k, row in data.items():
        w = run(k, row)
        (ROOT / f"essential{k}.json").write_text(json.dumps(w, separators=(",", ":")) + "\n")
