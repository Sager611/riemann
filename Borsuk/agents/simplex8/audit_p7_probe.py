#!/usr/bin/env python3
"""simplex8 audit: INDEPENDENT pointwise soundness test of p7cert's per-patch bounds.
Input: a p7probe dump (accepted patches: box index, facet axis, centre v, half-width sig, certified bound b) and the list of
boxes that was fed to p7probe.  For each dumped patch, sample admissible configurations s in the box (own geometry:
Gram/Cholesky, circumcentre, barycentric weights; admissible = lam > 0, r >= r0) and directions d = T(v + delta) in the
patch (T = L^{-T}, E(s_c) = L L'), compute Phi(d, s) = h(d) + h(-d) - ||d||_E(s) with h(d) = max <d, a(x)> over
K'_1(s) = {x : |x - p_1| <= |x - p_j| <= 1} solved independently (scipy SLSQP, convex), and check Phi <= b.
Usage: audit_p7_probe.py R0 BOXES.jsonl DUMP NSAMP SEED"""
import sys, json, math, time
import numpy as np
from scipy.optimize import minimize
R0S, BF, DF = sys.argv[1], sys.argv[2], sys.argv[3]; NS = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
r0 = float(R0S)
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def Eof(s):
    q = np.ones((5, 5)); np.fill_diagonal(q, 0)
    for k, (i, j) in enumerate(PAIRS): q[i, j] = q[j, i] = 1 - s[k]
    return np.array([[(q[0, i] + q[0, j] - q[i, j]) / 2 for j in range(1, 5)] for i in range(1, 5)])
def geometry(s):
    E = Eof(s)
    try: L = np.linalg.cholesky(E)
    except np.linalg.LinAlgError: return None
    P = np.vstack([np.zeros(4), L]); o = np.linalg.solve(2 * L, np.diag(E))
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[o, 1.0]); return P, o, lam, float(o @ o), E, L
def h(P, o, d):
    g = sum(d[j - 1] * (P[0] - P[j]) for j in range(1, 5))
    cons = [{'type': 'ineq', 'fun': lambda x: np.array([np.sum((x - P[j]) ** 2) - np.sum((x - P[0]) ** 2) for j in range(1, 5)])},
            {'type': 'ineq', 'fun': lambda x: 1 - np.sum((x - P) ** 2, axis=1)}]
    best = -np.inf
    for st in (o + 0.05 * (P[0] - o), o + 0.3 * g / (np.linalg.norm(g) + 1e-300), o - 0.3 * g / (np.linalg.norm(g) + 1e-300)):
        r_ = minimize(lambda x: -(g @ (x - o)), st, jac=lambda x: -g, constraints=cons, method='SLSQP', options={'maxiter': 1000, 'ftol': 1e-15})
        x = r_.x; dd = np.sum((x - P) ** 2, axis=1)
        if dd.max() <= 1 + 1e-10 and dd[0] <= dd[1:].min() + 1e-10: best = max(best, float(g @ (x - o)))
    return best
boxes = [json.loads(l) for l in open(BF)]
dump = [l.split() for l in open(DF) if l.strip()]
t0 = time.time(); tested = 0; maxgap = -np.inf; viol = 0; skipped = 0; arg = None
Tcache = {}
for rec in dump:
    bi, ax = int(rec[0]), int(rec[1]); v0 = np.array([float(t) for t in rec[2:6]]); sig = float(rec[6]); b = float(rec[7])
    lo = np.array(boxes[bi]['lo']); hi = np.array(boxes[bi]['hi'])
    if bi not in Tcache:
        sc = (lo + hi) / 2; Lc = np.linalg.cholesky(Eof(sc)); Tcache[bi] = np.linalg.inv(Lc).T
    T = Tcache[bi]
    got = 0
    for tr in range(60):
        if got >= NS: break
        u = rng.random(10); u = np.where(u < 0.15, 0.0, np.where(u > 0.85, 1.0, rng.random(10)))
        s = lo + u * (hi - lo); g_ = geometry(s)
        if g_ is None: continue
        P, o, lam, r, E, L = g_
        if lam.min() <= 0 or r < r0: continue
        dl = rng.uniform(-1, 1, 4); dl = np.where(np.abs(dl) > 0.8, np.sign(dl), dl) * sig; dl[ax] = 0
        d = T @ (v0 + dl)
        phi = h(P, o, d) + h(P, o, -d) - math.sqrt(d @ E @ d)
        gap = phi - b; tested += 1; got += 1
        if gap > maxgap: maxgap = gap; arg = dict(box=bi, b=b, phi=phi, r=r)
        if gap > 1e-8: viol += 1
    if got == 0: skipped += 1
print(json.dumps(dict(r0=R0S, dumped_patches=len(dump), tested_points=tested, patches_without_admissible_sample=skipped,
                      max_phi_minus_bound=float(maxgap), violations=viol, worst=arg, sec=round(time.time() - t0, 1))))
