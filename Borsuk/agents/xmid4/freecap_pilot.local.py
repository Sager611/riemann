"""Untrusted graph-first FREECAP pilot: no shape/direction grid."""

import json
from itertools import combinations, permutations
from math import sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from check import ROOT, active_rule, canonical, contacts
from interval_check import HI

Arr = NDArray[np.float64]
QPM = np.asarray(canonical(contacts(), HI)[0], dtype=float) * sqrt(float(HI / 3))
_, DECLARED = active_rule(canonical(contacts(), HI)[1])
SITES = np.asarray(DECLARED, dtype=float)
LIN = np.column_stack((-SITES[:, :3] @ (QPM[1:] - QPM[0])[:, :3], SITES[:, 3]))
BIAS = SITES[:, 4]
RNG = np.random.default_rng(168)


def search(fan: bool) -> tuple[float, tuple[int, ...], Arr] | None:
    if fan:
        n = 5
        edges = [(0, j) for j in range(1, 5)] + [(1, 2), (2, 3), (3, 4)]
        label_cases = [(a, a, b, b, a) for a, b in permutations(range(1, 5), 2)]
    else:
        n = 3
        edges = list(combinations(range(n), 2))
        label_cases = [(k,)*n for k in range(1, 5)]
    ei, ej = np.array(edges).T
    ci, cj = np.array([p for p in combinations(range(n+1), 2) if p not in edges]).T
    best = None
    for labels in label_cases:
        rows = np.arange(n)
        alts = np.array([[i for i in range(1, 5) if i != k] for k in labels])

        def distance(z: Arr) -> Arr:
            x = z[:-1].reshape(n+1, 4)
            return ((x[ei] - x[ej])**2).sum(axis=1) - 1

        def gaps(z: Arr) -> Arr:
            x = z[:-1].reshape(n+1, 4)
            sc = x[:n] @ LIN.T + BIAS
            return np.concatenate((
                float(HI) - (x*x).sum(axis=1),
                (1 - ((x[:, None, :] - QPM)**2).sum(axis=2)).ravel(),
                1 - ((x[ci] - x[cj])**2).sum(axis=1),
                0.5 - x[:, 3], np.array([-0.5 - x[-1, 3]]),
                (sc[rows, labels][:, None] - sc[rows[:, None], alts]).ravel(),
            )) - z[-1]

        for attempt in range(3):
            x0 = RNG.normal(0, .32, size=(n+1, 4))
            x0[-1] = [0, 0, 0, -.51]
            if fan and attempt == 0:
                x0[0, 3] = -.55
                x0[1:5, 3] = .28
            s = minimize(lambda z: -z[-1], np.r_[x0.ravel(), -.2], method='SLSQP',
                         constraints=[{'type': 'eq', 'fun': distance}, {'type': 'ineq', 'fun': gaps}],
                         options={'maxiter': 150, 'ftol': 1e-10})
            if min(gaps(s.x)) > -1e-7 and max(abs(distance(s.x))) < 1e-7:
                if best is None or s.x[-1] > best[0]:
                    best = s.x[-1], labels, s.x[:-1].reshape(n+1, 4)
            if best is not None and best[0] > 1e-5:
                return best
    return best


if __name__ == '__main__':
    for fan in (False, True):
        best = search(fan)
        print('fan' if fan else 'triangle', 'no feasible numerical candidate' if best is None else best[:2], flush=True)
        if best is not None and best[0] > 1e-5:
            (ROOT / 'freecap_seed.local.json').write_text(json.dumps([fan, best[1], best[2].tolist()]))
            break
