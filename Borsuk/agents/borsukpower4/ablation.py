"""Exact hard-case comparison. Integer score LP witnesses; fixed normals use the KKM dual."""

from fractions import Fraction as Q
from itertools import product

import numpy as np

from fit import sat_init, solve
from hard import Z, colour, dot
from pack import represent


def modes(k):
    return [(0, 1)] if k == 5 else list(product(range(5), (1, -1)))


def frame(x, k, j, s):
    if k == 5:
        return x[:5]
    q = x[j - 1] if j else (Z,) * 4
    return x[:4] + [q[:3] + (Q(3 * s, 5),)]


def evaluate(x, p, edges, weights):
    scores = [[dot(pt, a) + Q(b, 10**13) for a, b in zip(p, weights, strict=True)] for pt in x]
    lab = [{i for i in range(5) if r[i] == max(r)} for r in scores]
    return next(d for d, i, j in edges if lab[i] & lab[j])


def centred(x, edges, opt):
    z = np.array(x, float)
    n = len(x)
    mask = np.zeros((n, n), np.int64)
    for d, i, j in edges:
        if d > opt:
            mask[i, j] = mask[j, i] = 1
    for seed in range(100):
        order = np.random.default_rng(seed).permutation(n)
        with sat_init(mask[np.ix_(order, order)], 0) as v:
            y = solve(v, n, 50000)
        if y is None:
            raise AssertionError
        lab = y[np.argsort(order)]
        w = represent(z, lab, True)
        if w is None:
            continue
        y = colour(x, w)
        assert all(y[i] != y[j] for d, i, j in edges if d > opt)
        assert all(r[-1] == 0 for r in w)
        print("centred", seed, flush=True)
        return w
    return None
