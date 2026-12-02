#!/usr/bin/env python3
"""Bessel (Schoenberg/Bochner) LP for realisations of a graph as a diameter subgraph in R^d with averaging over a group whose
orbitals on pairs are given.  For points in R^d and every w > 0, [Omega_d(w |x_i - x_j|)] is PSD (Omega_d = Fourier transform of
the uniform measure on S^{d-1}); averaging over the group gives a PSD matrix in the orbital algebra.  Edge orbitals have distance
exactly 1; each non-edge orbital o has an unknown distribution mu_o of distances in [0, 1] (0 allowed: coincident points).
Mode 'srg' (rank-3: one edge orbital, one non-edge orbital; eigenvalues of A: K, r, s) or 'circ' (circulant Z_N with
dihedral averaging; edge shifts S).
Usage: bessel_lp.py d WMAX NW GRID srg N K r s     |  bessel_lp.py d WMAX NW GRID circ N S(comma)"""
import sys, json, numpy as np
from scipy.optimize import linprog
from scipy.special import jv, gamma
d, WMAX, NW, GRID, mode = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
nu = (d - 2) / 2.0
def Om(x):
    x = np.asarray(x, float); out = np.ones_like(x)
    nz = x > 1e-12
    out[nz] = gamma(d / 2.0) * (2.0 / x[nz]) ** nu * jv(nu, x[nz])
    return out
ws = np.linspace(WMAX / NW, WMAX, NW)
rho = np.linspace(0, 1, GRID)
rows = []; rhs = []
if mode == 'srg':
    N, K, r, s = int(sys.argv[6]), int(sys.argv[7]), float(sys.argv[8]), float(sys.argv[9])
    eig = [(K, N - 1 - K), (r, -1 - r), (s, -1 - s)]
    for w in ws:
        oe = float(Om(np.array([w]))[0]); on = Om(w * rho)
        for ea, eb in eig:
            rows.append(-eb * on); rhs.append(1 + ea * oe)        # -(1 + ea*oe + eb * sum mu*on) <= 0
    nvar = GRID; Aeq = [np.ones(GRID)]; beq = [1]
else:
    N = int(sys.argv[6]); S = {int(x) for x in sys.argv[7].split(',')}
    shifts = list(range(1, N // 2 + 1)); E = [x for x in shifts if x in S]; NE = [x for x in shifts if x not in S]
    nvar = GRID * len(NE)
    for w in ws:
        oe = float(Om(np.array([w]))[0]); on = Om(w * rho)
        for k in range(0, N // 2 + 1):
            const = 1 + sum(2 * oe * np.cos(2 * np.pi * k * x / N) for x in E)
            row = np.concatenate([-2 * np.cos(2 * np.pi * k * x / N) * on for x in NE])
            rows.append(row); rhs.append(const)
    Aeq = []; beq = []
    for o in range(len(NE)):
        v = np.zeros(nvar); v[o * GRID:(o + 1) * GRID] = 1; Aeq.append(v); beq.append(1)
res = linprog(np.zeros(nvar), A_ub=np.array(rows), b_ub=np.array(rhs), A_eq=np.array(Aeq), b_eq=beq, bounds=[(0, None)] * nvar, method='highs')
print(json.dumps({'d': d, 'mode': mode, 'WMAX': WMAX, 'NW': NW, 'grid': GRID, 'status': int(res.status), 'feasible': bool(res.status == 0)}))
