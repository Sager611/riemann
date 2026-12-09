"""Numerical seed only. Try one B chord coexisting with the fixed T4 chord."""

import json
from fractions import Fraction as Q
from math import sqrt
from sys import argv

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from check import ROOT, active_rule, canonical, chord, contacts

Arr = NDArray[np.float64]


def form(r: Q, alone: bool) -> dict[str, str | int | list[str]]:
    q, s = canonical(contacts(True), r)
    key, sites = active_rule(s)
    scale = np.array([sqrt(float(r / 3))] * 3 + [1.0])
    p = np.asarray(q, dtype=float) * scale
    t4_mid = (Q(0), Q(0), Q(0), Q(-11, 50))
    t4_u = (Q(1 / scale[0]).limit_denominator(2000), Q(0), Q(0))
    t4 = np.asarray(chord(t4_mid, t4_u, r), dtype=float) * scale
    incumbents = p if alone else np.vstack((p, t4))
    raw = np.asarray(sites, dtype=float)
    normals = np.column_stack((-raw[:, :3] @ (p[1:] - p[0])[:, :3], raw[:, 3]))
    bias = raw[:, 4]
    rng = np.random.default_rng(77)
    best = None
    for k in range(5):
        keep = np.arange(5) != k

        def constraints(z: Arr) -> Arr:
            x = z[:12].reshape(3, 4)
            # Margin on ball, contact and cross-pair constraints. Unit chord separate.
            pitch = x[:2] @ normals.T + bias
            return np.concatenate((
                float(r) - (x*x).sum(axis=1),
                (1 - ((x[:, None, :] - incumbents)**2).sum(axis=2)).ravel(),
                1 - ((x[:2] - x[2])**2).sum(axis=1),
                0.5 - x[:, 3], np.array([-0.5 - x[2, 3]]),
                (pitch[:, k:k+1] - pitch[:, keep]).ravel(),
            )) - z[-1]

        for _ in range(3):
            z0 = np.r_[rng.normal(0, 0.27, 12), -0.25]
            z0[11] = -0.51
            sol = minimize(lambda z: -z[-1], z0, method='SLSQP',
                           constraints=[{'type': 'ineq', 'fun': constraints},
                                        {'type': 'eq', 'fun': lambda z: ((z[:4] - z[4:8])**2).sum() - 1}],
                           options={'maxiter': 160, 'ftol': 1e-10})
            z = sol.x
            if constraints(z).min() > -1e-7 and abs(((z[:4] - z[4:8])**2).sum() - 1) < 1e-7:
                if best is None or z[-1] > best[1][-1]:
                    best = k, z
    if best is None:
        raise ValueError(f'no candidate at {r}')
    k, z = best
    print(f'{r} {key} cell {k}, numerical slack {z[-1]:.8f}; chord h=({z[3]:.5f},{z[7]:.5f})', flush=True)
    if z[-1] <= 0:
        raise ValueError('no positive slack')
    a, b, pole = z[:12].reshape(3, 4) / scale
    if a[3] < b[3]:
        a, b = b, a
    mid = (a + b) / 2
    d = a - b
    u = d[:3] / (1 + d[3])

    def rationalize(v: Arr) -> list[str]:
        return [str(Q(float(x)).limit_denominator(2000)) for x in v]

    return {'r': str(r), 'rule': key, 't4_cell': 0, 'pow_cell': k,
            't4_mid': list(map(str, t4_mid)), 't4_u': list(map(str, t4_u)),
            'pow_mid': rationalize(mid), 'pow_u': rationalize(u), 'pole': rationalize(pole)}


if __name__ == '__main__':
    rows = [form(r, 'alone' in argv) for r in (Q(71, 200), Q(17, 50))]
    if 'alone' not in argv:
        (ROOT / 'witnesses.json').write_text(json.dumps(rows, indent=2) + '\n')
