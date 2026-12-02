#!/usr/bin/env python3
"""simplex8 audit: INDEPENDENT pointwise soundness test of p7cert's per-patch bounds.
Input: a p7probe dump (accepted patches: box index, facet axis, centre v, half-width sig, certified bound b) and the list of
boxes that was fed to p7probe.  For each dumped patch, sample admissible configurations s in the box (own geometry:
Gram/Cholesky, circumcentre, barycentric weights; admissible = lam > 0, r >= r0) and directions d = T(v + delta) in the
patch (T = L^{-T}, E(s_c) = L L'), compute Phi(d, s) = h(d) + h(-d) - ||d||_E(s) with h(d) = max <d, a(x)> over
K'_1(s) = {x : |x - p_1| <= |x - p_j| <= 1} solved independently (scipy SLSQP, convex), and check Phi <= b.
Usage: audit_p7_probe.py R0 BOXES.jsonl DUMP NSAMP SEED   |   audit_p7_probe.py selftest (Phi = 0 at the exact falsifier)"""
import sys, json, math, time
import numpy as np
from scipy.optimize import minimize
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
if sys.argv[1] == 'selftest':
    # validation of the Phi evaluator.  (1) Falsifier: x, y lie in K'_1 with |x - y| = 1, so for d = E^{-1}(a_x - a_y):
    # ||d||_E = 1 and Phi(d) >= 0, h(d) >= <d, a_x> (the solver must not underestimate h).  (K'_1 is larger than K n C_1,
    # so Phi(d) > 0 is expected.)  (2) Regular contacts s = 0: max over ||d||_E = 1 of h(d) + h(-d) = diam K'_1 = sqrt(3 - sqrt 5)
    # (Lemma REG, true value) -- a two-sided check.
    from fractions import Fraction as Fr
    D = json.load(open('Borsuk/agents/p7cert/falsifier_points.json'))
    C = [[Fr(t) for t in p] for p in D['contacts']]; X = [Fr(t) for t in D['x']]; Y = [Fr(t) for t in D['y']]
    sv = [float(1 - sum((C[a][i] - C[b][i]) ** 2 for i in range(4))) for a, b in PAIRS]
    P, o, lam, r, E, L = geometry(sv)
    ax_ = np.array([float(sum(X[i] * (C[0][i] - C[j][i]) for i in range(4))) for j in range(1, 5)])
    ay_ = np.array([float(sum(Y[i] * (C[0][i] - C[j][i]) for i in range(4))) for j in range(1, 5)])
    d = np.linalg.solve(E, ax_ - ay_)
    nE = math.sqrt(d @ E @ d); ph = h(P, o, d) + h(P, o, -d) - nE
    print(json.dumps(dict(selftest='falsifier', r=r, normE=nE, phi=ph, phi_neg=h(P, o, -d) + h(P, o, d) - nE, h_plus=h(P, o, d), a_x_dot=float(d @ ax_))))
    rng = np.random.default_rng(1); mx = -9
    for _ in range(200):
        dd = rng.normal(size=4); dd /= math.sqrt(dd @ E @ dd); mx = max(mx, h(P, o, dd) + h(P, o, -dd) - 1)
    print(json.dumps(dict(selftest='falsifier random directions (K\'_1 diameter - 1, any sign)', max_phi=mx)))
    P, o, lam, r, E, L = geometry([0.0] * 10); T = np.linalg.inv(L).T
    f = lambda w: -(h(P, o, T @ w / np.linalg.norm(w)) + h(P, o, -T @ w / np.linalg.norm(w)))
    W = [rng.normal(size=4) for _ in range(300)]; vals = sorted((f(w), i) for i, w in enumerate(W))
    best = min(minimize(f, W[i], method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-10, 'maxiter': 2000}).fun for _, i in vals[:4])
    print(json.dumps(dict(selftest='regular contacts, r = %.4f' % r, max_diam=-best, expected=math.sqrt(3 - math.sqrt(5)), random_best=-vals[0][0])))
    sys.exit(0)
R0S, BF, DF = sys.argv[1], sys.argv[2], sys.argv[3]; NS = int(sys.argv[4]); rng = np.random.default_rng(int(sys.argv[5]))
r0 = float(R0S)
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
    # vectorised admissibility filter: 4000 corner-biased candidates, keep lam > 0 and r >= r0, prefer smallest r
    U = rng.random((4000, 10)); U = np.where(U < 0.15, 0.0, np.where(U > 0.85, 1.0, rng.random((4000, 10))))
    Sc = lo + U * (hi - lo)
    Es = np.array([Eof(x) for x in Sc]); eps = np.diagonal(Es, axis1=1, axis2=2)
    try: lam4 = np.linalg.solve(Es, eps[..., None] / 2)[..., 0]
    except np.linalg.LinAlgError: lam4 = np.full((len(Sc), 4), -1.0)
    rr = np.einsum('ni,ni->n', lam4, eps) / 2; l0 = 1 - lam4.sum(1)
    ev = np.linalg.eigvalsh(Es)[:, 0]
    adm = np.flatnonzero((lam4.min(1) > 0) & (l0 > 0) & (rr >= r0) & (ev > 1e-9))
    if len(adm):
        order = adm[np.argsort(rr[adm])]
        pick = list(order[:max(1, NS // 2)]) + list(rng.choice(adm, size=min(len(adm), NS - max(1, NS // 2)), replace=False))
    else: pick = []
    for ii in pick:
        s = Sc[ii]; g_ = geometry(s)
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
