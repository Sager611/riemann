#!/usr/bin/env python3
"""cover3.py — k-point covers of the cone Z = E ∪ C (E = unit K_{d-2}, C = odd Reuleaux cycle C_n on the S^2 link)
by unit spheres around w_1..w_k, with all pairwise |w_i w_j| <= 1 - MARG (so no real edges among the w's) and no
proper sub-family covering Z (checked a posteriori).  Then every (d+1)-colouring forbids c(w_1) = ... = c(w_k).
Pattern: for each w_i a set A_i of E-indices and C-indices it must touch: 'E:012/C:01' etc.
Usage: cover3.py d n starts seed MARG pattern1 pattern2 ... (one pattern per w_i), e.g.
   cover3.py 8 5 6 1 0.02 E:01/C:02 E:23/C:13 E:45/C:24
Saves [local path] (z vector) and prints JSON with distances.
"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, itertools
import numpy as np
from scipy.optimize import minimize

d = int(sys.argv[1]); NC = int(sys.argv[2]); NS = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
MARG = float(sys.argv[5]); PATS = sys.argv[6:]
MC = 0.02; LB = 0.05
MINMAX = PATS and PATS[0] == 'minmax'
if MINMAX: PATS = PATS[1:]
K = len(PATS); SC = (NC - 1) // 2
m = d - 2; du = m - 1
Em = np.eye(m) - 1.0 / m
U_, s_, _ = np.linalg.svd(Em)
Ecoord = U_[:, :m - 1] * s_[:m - 1]
Ecoord /= np.linalg.norm(Ecoord[0] - Ecoord[1])
R2 = (Ecoord[0] ** 2).sum(); rho2 = 1 - R2
EDGES_C = [(k, (k + SC) % NC) for k in range(NC)]
N = m + NC + K
iw = [m + NC + i for i in range(K)]

def parse(p):
    e, c = p.split('/')
    return [int(ch, 16) for ch in e[2:]], [int(ch, 16) for ch in c[2:]]
A = [parse(p) for p in PATS]
cov = set()
for (ea, ca) in A:
    cov |= set(ea) | {m + c for c in ca}
assert cov == set(range(m + NC)), 'pattern does not cover Z'

def pts(z):
    P = np.zeros((N, d)); P[:m, :du] = Ecoord
    k3 = 3 * NC
    P[m:m + NC, du:] = z[:k3].reshape(NC, 3)
    for i in range(K):
        P[iw[i]] = z[k3 + i * d:k3 + (i + 1) * d]
    return P

eq = [(m + a, m + b) for (a, b) in EDGES_C]
for i, (ea, ca) in enumerate(A):
    eq += [(iw[i], j) for j in ea] + [(iw[i], m + c) for c in ca]
eqs = set(tuple(sorted(p)) for p in eq)
ineq = []; ineqm = []
for a in range(N):
    for b in range(a + 1, N):
        if (a, b) in eqs or (a < m and b < m) or (a < m and m <= b < m + NC):
            continue
        if a in iw and b in iw:
            ineqm.append((a, b))
        else:
            ineq.append((a, b))
ia = np.array([p[0] for p in eq]); ib = np.array([p[1] for p in eq])
ja = np.array([p[0] for p in ineq]); jb = np.array([p[1] for p in ineq])
ka = np.array([p[0] for p in ineqm], dtype=int); kb = np.array([p[1] for p in ineqm], dtype=int)

def ceq(z):
    P = pts(z); c = z[:3 * NC].reshape(NC, 3)
    return np.r_[(c ** 2).sum(1) - rho2, ((P[ia] - P[ib]) ** 2).sum(1) - 1.0]
isC = np.array([(m <= a < m + NC) and (m <= b < m + NC) for a, b in ineq])
def cin(z):
    P = pts(z)
    dd = ((P[ja] - P[jb]) ** 2).sum(1)
    out = np.r_[1.0 - dd - MC * isC, dd - LB]
    if len(ka):
        dk = ((P[ka] - P[kb]) ** 2).sum(1)
        out = np.r_[out, (1.0 - MARG) ** 2 - dk, dk - LB]
    return out
def pen(z):
    return (ceq(z) ** 2).sum() + (np.minimum(cin(z), 0) ** 2).sum()
def slack(z):    # maximise the minimum slack of non-contact pairs (robustness), via -min
    return -cin(z).min()

best = None; bestviol = 9.0
for st in range(NS):
    ang = 2 * math.pi * np.arange(NC) / NC * SC
    h = rng.uniform(-0.9, 0.9) * math.sqrt(rho2); rr = math.sqrt(rho2 - h * h)
    c0 = np.c_[rr * np.cos(ang), rr * np.sin(ang), np.full(NC, h)]
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); c0 = c0 @ Q
    z = np.r_[c0.ravel(), rng.normal(size=K * d) * 0.4]
    z = minimize(lambda y: 1e4 * pen(y), z, method='L-BFGS-B', options={'maxiter': 30000, 'ftol': 1e-16, 'gtol': 1e-12}).x
    res = minimize(lambda y: 0.0 * y[0], z, method='SLSQP', constraints=[{'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cin}],
                   options={'maxiter': 2000, 'ftol': 1e-14})
    z = res.x
    if MINMAX and np.abs(ceq(z)).max() < 1e-7 and cin(z).min() > -1e-7:
        # minimise t = max |w_i w_j|^2 subject to the constraints (w-pair constraints replaced by <= t)
        def wd(y):
            P = pts(y); return ((P[ka] - P[kb]) ** 2).sum(1)
        def cin2(yt):
            y, tt = yt[:-1], yt[-1]
            P = pts(y)
            return np.r_[1.0 - ((P[ja] - P[jb]) ** 2).sum(1), tt - wd(y)]
        yt0 = np.r_[z, wd(z).max()]
        rr = minimize(lambda yt: yt[-1], yt0, method='SLSQP', constraints=[{'type': 'eq', 'fun': lambda yt: ceq(yt[:-1])}, {'type': 'ineq', 'fun': cin2}],
                      options={'maxiter': 4000, 'ftol': 1e-15})
        z = rr.x[:-1]
    viol = max(np.abs(ceq(z)).max(), max(0.0, -cin(z).min()))
    bestviol = min(bestviol, viol)
    if viol < 1e-9:
        P = pts(z)
        Dw = [math.sqrt(((P[a] - P[b]) ** 2).sum()) for a, b in ineqm]
        if best is None or max(Dw) < best[0]:
            best = (max(Dw), z.copy())
out = {'d': d, 'NC': NC, 'patterns': PATS, 'starts': NS, 'best violation': bestviol}
if best is None:
    out['feasible'] = False
else:
    z = best[1]; P = pts(z)
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    T = [[j for j in range(m + NC) if abs(D[w, j] - 1) < 1e-7] for w in iw]
    subcover = [list(s) for r in range(1, K) for s in itertools.combinations(range(K), r)
                if set().union(*[set(T[i]) for i in s]) == set(range(m + NC))]
    cC = z[:3 * NC].reshape(NC, 3)
    Gc = cC @ cC.T
    nonedge = [round(float(Gc[k, (k + 1) % NC]), 5) for k in range(NC)]
    out.update({'feasible': True, 'max |w_i w_j|': round(best[0], 6), 'contacts': T, 'covering subfamilies': subcover,
                'max dist overall': round(float(D.max()), 9), 'C non-edge inner products x_{k,k+1}': nonedge,
                'rho2': round(rho2, 6), 'sig': round(rho2 - 0.5, 6)})
    np.save((_paths_os.path.join(_paths_tmp(), 'cover3_best.npy')), z)
print(json.dumps(out))
