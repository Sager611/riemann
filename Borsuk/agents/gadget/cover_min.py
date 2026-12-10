#!/usr/bin/env python3
"""cover_min.py — minimum length of a two-sphere-cover virtual edge over the cone Z = E ∪ C in R^d.
  E = unit regular simplex K_{d-2} in U = R^{d-3}; C = 5-cycle (edges k ~ k+2) on the S^2 link of E (radius rho);
  w1 at distance 1 from E1 ∪ C1, w2 at distance 1 from E2 ∪ C2 (E1 ∪ E2 = E, C1 ∪ C2 = C); all distances <= 1
  except w1-w2, which is minimised.  Penalty warm start, then SLSQP polish with exact constraints.
Usage: cover_min.py d starts seed pattern [pattern ...]     pattern = k1,k2,C1,C2 (E1 = first k1, E2 = last k2)
Output: one JSON line per pattern: min |w1w2| found (feasible to 1e-9), and the contact sets realised.
"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math
import numpy as np
from scipy.optimize import minimize

d = int(sys.argv[1]); NS = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
NC = 5
ARGS = sys.argv[4:]
if ARGS and ARGS[0].startswith('n='):
    NC = int(ARGS[0][2:]); ARGS = ARGS[1:]
SC = (NC - 1) // 2
m = d - 2; du = m - 1
Em = np.eye(m) - 1.0 / m
U_, s_, _ = np.linalg.svd(Em)
Ecoord = U_[:, :m - 1] * s_[:m - 1]
Ecoord /= np.linalg.norm(Ecoord[0] - Ecoord[1])
R2 = (Ecoord[0] ** 2).sum(); rho2 = 1 - R2
EDGES_C = [(k, (k + SC) % NC) for k in range(NC)]
N = m + NC + 2; iw1, iw2 = m + NC, m + NC + 1

def pts(z):
    P = np.zeros((N, d)); P[:m, :du] = Ecoord
    k3 = 3 * NC
    P[m:m + NC, du:] = z[:k3].reshape(NC, 3); P[iw1] = z[k3:k3 + d]; P[iw2] = z[k3 + d:k3 + 2 * d]
    return P

def run(k1, k2, C1, C2):
    E1 = list(range(k1)); E2 = list(range(m - k2, m))
    eq = [(m + a, m + b) for (a, b) in EDGES_C] + [(iw1, i) for i in E1] + [(iw1, m + k) for k in C1] \
        + [(iw2, i) for i in E2] + [(iw2, m + k) for k in C2]
    eqs = set(tuple(sorted(p)) for p in eq)
    ineq = [(a, b) for a in range(N) for b in range(a + 1, N) if (a, b) not in eqs and not (a < m and b < m)
            and not (a < m and m <= b < m + NC) and (a, b) != (iw1, iw2)]
    ia = np.array([p[0] for p in eq]); ib = np.array([p[1] for p in eq])
    ja = np.array([p[0] for p in ineq]); jb = np.array([p[1] for p in ineq])
    def ceq(z):
        P = pts(z); c = z[:3 * NC].reshape(NC, 3)
        return np.r_[(c ** 2).sum(1) - rho2, ((P[ia] - P[ib]) ** 2).sum(1) - 1.0]
    def cin(z):
        P = pts(z)
        return 1.0 - ((P[ja] - P[jb]) ** 2).sum(1)
    def pen(z):
        return (ceq(z) ** 2).sum() + (np.minimum(cin(z), 0) ** 2).sum()
    def f(z):
        P = pts(z); return ((P[iw1] - P[iw2]) ** 2).sum()
    best = None
    for st in range(NS):
        ang = 2 * math.pi * np.arange(NC) / NC * SC
        h = rng.uniform(-0.9, 0.9) * math.sqrt(rho2); rr = math.sqrt(rho2 - h * h)
        c0 = np.c_[rr * np.cos(ang), rr * np.sin(ang), np.full(NC, h)]
        Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); c0 = c0 @ Q
        z = np.r_[c0.ravel(), rng.normal(size=2 * d) * 0.4]
        for lam in (0.0, 1e-3, 1e-2):
            z = minimize(lambda y: lam * f(y) + 1e4 * pen(y), z, method='L-BFGS-B',
                         options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12}).x
        res = minimize(f, z, method='SLSQP', constraints=[{'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cin}],
                       options={'maxiter': 2000, 'ftol': 1e-14})
        z = res.x
        viol = max(np.abs(ceq(z)).max(), max(0.0, -cin(z).min()))
        if viol < 1e-9:
            val = math.sqrt(f(z))
            if best is None or val < best[0]:
                best = (val, z.copy())
    out = {'d': d, 'NC': NC, 'pattern': [k1, k2, ''.join(map(str, C1)), ''.join(map(str, C2))], 'starts': NS}
    if best is None:
        out['feasible'] = False
    else:
        val, z = best; P = pts(z)
        D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
        T1 = [i for i in range(N - 2) if abs(D[iw1, i] - 1) < 1e-6]; T2 = [i for i in range(N - 2) if abs(D[iw2, i] - 1) < 1e-6]
        out.update({'feasible': True, 'min |w1w2|': round(val, 7), 'T(w1)': T1, 'T(w2)': T2,
                    'w1 = E vertex?': bool(np.abs(D[iw1, :m]).min() < 1e-4), 'w2 = E vertex?': bool(np.abs(D[iw2, :m]).min() < 1e-4),
                    'min dist w to C': round(float(min(D[iw1, m:m + NC].min(), D[iw2, m:m + NC].min())), 5)})
        np.save((_paths_os.path.join(_paths_tmp(), 'cover_%d_%s.npy')) % (d, '_'.join(map(str, out['pattern']))), z)
    print(json.dumps(out), flush=True)

def parse(s):
    return [int(ch, 16) for ch in s if ch != '-']

for pat in ARGS:
    if pat.startswith('rand'):
        # random cover patterns: 'randK' = K random patterns
        K = int(pat[4:])
        for _ in range(K):
            k1 = int(rng.integers(0, m + 1)); k2 = int(rng.integers(m - k1, m + 1))
            r1 = rng.random(NC) < rng.uniform(0.2, 0.8)
            r2 = ~r1 | (rng.random(NC) < 0.2)
            run(k1, k2, [i for i in range(NC) if r1[i]], [i for i in range(NC) if r2[i]])
        continue
    k1, k2, C1, C2 = pat.split(',')
    run(int(k1), int(k2), parse(C1), parse(C2))
