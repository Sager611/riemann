"""Policy certificates for fixed normals. Search over rational cycle inequalities."""

import json
from itertools import permutations
from math import lcm

import numpy as np

from ablation import centred, evaluate, frame, modes
from hard import ROOT, dot, geometry, sq, floor

CYC = [c for k in range(2, 6) for c in permutations(range(5), k) if c[0] == min(c)]


def paths(c):
    w = [0] * 5
    for _ in range(5):
        old = w
        w = [min(old[i], min(c[i][j] + old[j] for j in range(5) if i != j)) for i in range(5)]
    return [v - w[0] for v in w]


def cyclemin(c):
    return min(
        sum(c[i][j] for i, j in zip(group, group[1:] + group[:1], strict=True)) for group in CYC
    )


def policies(q, pairs, mat, it=500):
    v = q[:, None, :] - q[:, :, None]
    C = np.maximum(v[pairs[:, 0]], v[pairs[:, 1]])
    for i in range(5):
        C[:, i, i] = -10
    w = np.zeros(5)
    N = 10**1000

    def cost(a, i, j):
        s, t = pairs[a]
        return max(mat[s][j] - mat[s][i], mat[t][j] - mat[t][i])

    # Each policy fixes all minimizing pairs or all maximizing rival labels.
    for t in range(it):
        val = C + w[None, None, :]
        h = val.max(2)
        u = h.min(0)
        if t in (0, 10, 50, it - 1) or t % 80 == 79:
            chosen = h.argmin(0)
            c = [[-cost(chosen[i], i, j) for j in range(5)] for i in range(5)]
            if cyclemin(c) >= 0:
                return -1, paths(list(zip(*c, strict=True))), pairs[chosen].tolist()
            win = val.argmax(2)
            v1 = [[N] * 5 for _ in range(5)]
            for i, j in permutations(range(5), 2):
                valid = np.where(win[:, i] == j)[0]
                if not len(valid):
                    continue
                k = valid[C[valid, i, j].argmin()]
                v1[i][j] = cost(k, i, j)
                tie = valid[C[valid, i, j] < C[k, i, j] + 1.0e-14]
                for a in tie:
                    v1[i][j] = min(v1[i][j], cost(a, i, j))
            if cyclemin(v1) > 0:
                return 1, paths([[v1[i][j] - 1 for j in range(5)] for i in range(5)]), None
        w = (w + u) / 2
        w -= w[0]
    from dc import dc

    result = dc(pairs, mat)
    if result is not None:
        return 1, result, None
    from fallback import decide

    alt = decide(pairs, mat, q)
    if alt is not None:
        return alt
    return 0, None, None


def fixed_exact(x, edges, k, j, s):
    p = frame(x, k, j, s)
    M = [[dot(a, b) for b in p] for a in x]
    scale = 10 * lcm(*(v.denominator for row in M for v in row))
    mat = [[int(t * scale) for t in r] for r in M]
    q = np.array(M, float)
    pairs = np.array([(i, j) for _, i, j in edges])
    raw = evaluate(x, p, edges, [0] * 5)
    lo = 0
    hi = len(edges)
    upper = raw
    weights = [0] * 5
    witness = None
    for _ in range(25):
        if hi - lo <= 1:
            break
        m = (lo + hi) // 2
        act, w, b = policies(q, pairs[:m], mat)
        if act == 0:
            print("undecided", k, j, s, m, flush=True)
            break
        lab = []
        for pt in mat:
            scores = [t + a for t, a in zip(pt, w, strict=True)]
            lab.append({i for i in range(5) if scores[i] == max(scores)})
        if act == 1:
            val = next(d for d, i, j in edges if lab[i] & lab[j])
            assert val < edges[m - 1][0], (val, m)
            lo = m
            if val < upper:
                upper = val
                weights = w
        else:
            assert all(i in lab[a] and i in lab[c] for i, (a, c) in enumerate(b))
            witness = [w, b]
            hi = m
    print(k, j, s, floor(raw), floor(upper), floor(edges[hi - 1][0]), lo, hi, flush=True)
    return [[j, s], scale, weights, witness]


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    out = {}
    for key, row in data.items():
        k = int(key)
        x, edges = geometry(row)
        opt = sq(x[row[2]], x[row[3]])
        h = centred(x, edges, opt)
        results = [fixed_exact(x, edges, k, j, s) for j, s in modes(k)]
        out[key] = [h, results]
    (ROOT / "ablation.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
