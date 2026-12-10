#!/usr/bin/env python3
"""fano1.py — can three points p_1, p_2, p_3 on the circle link C_F of a unit K_{d-1} (= F) cover a colour-complete
cone Z = E' ∪ C' (E' = unit K_{d-2}, C' = 5-cycle with edges k~k+2 in the S^2 link of E') by their unit spheres,
with all distances <= 1 (diameter 1 for F ∪ {p} ∪ Z) and |p_i p_j| <= 1 - MARG?
Then in every (d+1)-colouring {p_1,p_2,p_3} is not monochromatic, while each p_i has list {alpha, beta}.
Variables: angles of p_i on C_F, all coordinates of E' and C' (free in R^d).
Pattern: 'E:01/C:02' per p_i (indices into E' (0..d-3) and C' (0..4)).
Usage: fano1.py d starts seed MARG pat1 pat2 pat3
"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, itertools
import numpy as np
from scipy.optimize import minimize

d = int(sys.argv[1]); NS = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); MARG = float(sys.argv[4])
PATS = sys.argv[5:]; K = len(PATS)
mF = d - 1; mE = d - 2; NC = 5
# F: regular simplex with d-1 vertices in the hyperplane x_{d-1} = x_d = 0 ... build in R^{d-2} (first d-2 coords)
def simplex(n, dim):
    Em = np.eye(n) - 1.0 / n
    U_, s_, _ = np.linalg.svd(Em)
    X = U_[:, :n - 1] * s_[:n - 1]
    X /= np.linalg.norm(X[0] - X[1])
    P = np.zeros((n, dim)); P[:, :n - 1] = X
    return P
F = simplex(mF, d)            # spans first d-2 coords, centroid 0
RF2 = (F[0] ** 2).sum(); rhoF = math.sqrt(1 - RF2)   # circle link radius, in the plane of coords d-2, d-1
def circ(phi):
    p = np.zeros(d); p[d - 2] = rhoF * math.cos(phi); p[d - 1] = rhoF * math.sin(phi); return p
thetaF = math.acos(1.0 / d)    # chord-1 angle on C_F
def parse(p):
    e, c = p.split('/')
    return [int(ch, 16) for ch in e[2:]], [int(ch, 16) for ch in c[2:]]
A = [parse(p) for p in PATS]
cov = set()
for (ea, ca) in A:
    cov |= set(ea) | {mE + c for c in ca}
assert cov == set(range(mE + NC)), 'not a cover'
NZ = mE + NC
EDGES_C = [(k, (k + 2) % 5) for k in range(5)]
# point list: F (fixed) [0..mF-1], p_i [mF..mF+K-1], Z [mF+K .. mF+K+NZ-1]
NP = mF + K + NZ
iP = list(range(mF, mF + K)); iZ = list(range(mF + K, NP))
def pts(z):
    P = np.zeros((NP, d)); P[:mF] = F
    for i in range(K):
        P[iP[i]] = circ(z[i])
    P[mF + K:] = z[K:].reshape(NZ, d)
    return P
eq = []
for a in range(mE):
    for b in range(a + 1, mE):
        eq.append((iZ[a], iZ[b]))
for a in range(mE):
    for c in range(NC):
        eq.append((iZ[a], iZ[mE + c]))
for (a, b) in EDGES_C:
    eq.append((iZ[mE + a], iZ[mE + b]))
for i, (ea, ca) in enumerate(A):
    eq += [(iP[i], iZ[j]) for j in ea] + [(iP[i], iZ[mE + c]) for c in ca]
eqs = set(tuple(sorted(p)) for p in eq)
ineq = []; ineqP = []
for a in range(NP):
    for b in range(a + 1, NP):
        if (a, b) in eqs or (a < mF and b < mF): continue
        if a < mF and b in iP: continue      # p on C_F: distance 1 to F automatically
        if a in iP and b in iP: ineqP.append((a, b)); continue
        ineq.append((a, b))
ia = np.array([p[0] for p in eq]); ib = np.array([p[1] for p in eq])
ja = np.array([p[0] for p in ineq]); jb = np.array([p[1] for p in ineq])
ka = np.array([p[0] for p in ineqP]); kb = np.array([p[1] for p in ineqP])
def ceq(z):
    P = pts(z); return ((P[ia] - P[ib]) ** 2).sum(1) - 1.0
def cin(z):
    P = pts(z)
    return np.r_[1.0 - ((P[ja] - P[jb]) ** 2).sum(1), (1 - MARG) ** 2 - ((P[ka] - P[kb]) ** 2).sum(1)]
def pen(z):
    return (ceq(z) ** 2).sum() + (np.minimum(cin(z), 0) ** 2).sum()
best = None; bestv = 9
for st in range(NS):
    phis = rng.uniform(-thetaF / 2, thetaF / 2, size=K)
    Z0 = rng.normal(size=(NZ, d)) * 0.3
    z = np.r_[phis, Z0.ravel()]
    z = minimize(lambda y: 1e4 * pen(y), z, method='L-BFGS-B', options={'maxiter': 40000, 'ftol': 1e-16, 'gtol': 1e-12}).x
    res = minimize(lambda y: 0.0 * y[0], z, method='SLSQP', constraints=[{'type': 'eq', 'fun': ceq}, {'type': 'ineq', 'fun': cin}],
                   options={'maxiter': 3000, 'ftol': 1e-15})
    z = res.x
    v = max(np.abs(ceq(z)).max(), max(0.0, -cin(z).min()))
    bestv = min(bestv, v)
    if v < 1e-9:
        P = pts(z); mp = max(math.sqrt(((P[a] - P[b]) ** 2).sum()) for a, b in ineqP)
        if best is None or mp < best[0]:
            best = (mp, z.copy())
out = {'d': d, 'patterns': PATS, 'starts': NS, 'MARG': MARG, 'best violation': bestv}
if best is None:
    out['feasible'] = False
else:
    z = best[1]; P = pts(z)
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    T = [[j for j in range(NZ) if abs(D[iP[i], iZ[j]] - 1) < 1e-7] for i in range(K)]
    sub = [list(s) for r in range(1, K) for s in itertools.combinations(range(K), r) if set().union(*[set(T[i]) for i in s]) == set(range(NZ))]
    out.update({'feasible': True, 'max |p_i p_j|': round(best[0], 6), 'angles (deg)': [round(math.degrees(a), 3) for a in z[:K]],
                'contacts': T, 'covering subfamilies': sub, 'max dist': round(float(D.max()), 9)})
    np.save((_paths_os.path.join(_paths_tmp(), 'fano1_best.npy')), z)
print(json.dumps(out))
