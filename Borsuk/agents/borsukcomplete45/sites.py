"""Discrete optimization of five nearest-neighbour sites from the sample."""

import json
from math import isqrt

import numpy as np

from core import ROOT, WORK, A, M
from map import diameters, timing
from retune import DEST
from rules import RULES, encode, vor
from sample import Sample, known, read

OUT = ROOT / "sites"


def trial(s: Sample) -> None:
    file = OUT / (s.name + ".json")
    if file.exists():
        return
    start = timing()
    choices, _, _, _, vals = json.loads((RULES / file.name).read_text())
    w = np.array(json.loads((DEST / file.name).read_text())[0][1]) / 1.0e8
    centre = -w[:, :4].T @ w[:, 4]
    x = s.floats
    q = (x * x).sum(1)

    def nearest(u: A) -> list[int]:
        return np.argmin(q[:, None] - 2 * x @ u.T, axis=0).tolist()

    candidates = [nearest(centre + v * w[:, :4]) for v in (0.35, 0.45, 0.55, 0.65, 0.75, 0.9)]
    assert all(len(set(c)) == 5 for c in candidates)

    def evaluate(ids: list[list[int]]) -> list[list[int]]:
        return diameters(s.x, [encode(vor(s.x, p)) for p in ids])

    scores = vals[:8] + evaluate(candidates)
    seeds = choices + candidates
    best = min(range(len(scores)), key=lambda i: scores[i][0])
    sol = seeds[best]
    record = scores[best]
    nearest_rows = []
    for j in range(5):
        row = x - (centre + 0.52 * w[j, :4])
        nearest_rows.append(np.argsort(np.sum(row * row, 1)).tolist())
    # Align labels to the previously fitted regular fan.
    from scipy.optimize import linear_sum_assignment

    _, order = linear_sum_assignment(-w[:, :4] @ x[sol].T)
    sol = [sol[i] for i in order]
    for k in range(3):
        if record[0] < (9350000**2):
            break
        pool = []
        for i in range(5):
            for j in nearest_rows[i][k * 2 : k * 2 + 2]:
                if j in sol:
                    continue
                pool.append(sol[:i] + [j] + sol[i + 1 :])
        if not pool:
            continue
        vs = evaluate(pool)
        t = min(range(len(vs)), key=lambda i: vs[i][0])
        if vs[t][0] < record[0]:
            sol = pool[t]
            record = vs[t]
    record = evaluate([sol])[0]
    tmp = WORK / "swaps"
    tmp.write_text(json.dumps([sol, record], separators=(",", ":")) + "\n")
    tmp.replace(file)
    print(s.name, (isqrt(record[0]) + 1) / M, round(timing() - start, 3), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    OUT.mkdir(exist_ok=True)
    for path in known():
        trial(read(path))
