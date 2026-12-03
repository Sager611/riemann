#!/usr/bin/env python3
"""anchor2.py (agent crux3): two-anchor X-free test for the two-sided case of a set-dependent decision rule.  For a two-sided set
(highest point p₊ with x4 ≥ β, lowest p₋ with x4 ≤ −β) every point lies in L = Ω ∩ B(p₊,1) ∩ B(p₋,1) ∩ {x4(p₋) ≤ x4 ≤ x4(p₊)}
(convex).  Sample L (ray shooting to the boundary from an interior point + interior points), then minimise over rotations Q the
max cell diameter of the central simplex fan on the sample (random rotations + Nelder–Mead on so(4)); also the two pole fans.
Numerical (sample-based: a LOWER estimate of each cell diameter).  Usage: anchor2.py WITNESS.json NB NROT SEED"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
J = json.load(open(sys.argv[1])); NB, NROT, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); R2 = float(Fr(J['R2'])); P = X[:4]
W = X[4:]; pp = W[np.argmax(W[:, 3])]; pm = W[np.argmin(W[:, 3])]; hi, lo = pp[3], pm[3]
balls = [(np.zeros(4), R2)] + [(q, 1.0) for q in P] + [(pp, 1.0), (pm, 1.0)]
def inside(Y): 
    ok = (Y[:, 3] <= hi + 1e-12) & (Y[:, 3] >= lo - 1e-12)
    for c, rr in balls: ok &= ((Y - c) ** 2).sum(1) <= rr + 1e-12
    return ok
# interior point: average of rejection samples
Z = rng.normal(size=(200000, 4)) * 0.35; Z = Z[inside(Z)]; c0 = Z.mean(0); assert inside(c0[None])[0]
D = rng.normal(size=(NB, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True)
tmax = np.full(NB, np.inf)
for c, rr in balls:              # |c0 + t d - c|^2 = rr  ->  t = -b + sqrt(b^2 - (|c0-c|^2 - rr))
    w = c0 - c; b = D @ w; disc = b * b - (w @ w - rr); tmax = np.minimum(tmax, -b + np.sqrt(np.maximum(disc, 0)))
for s, h in ((1, hi), (-1, -lo)):  # s*x4 <= h
    dn = s * D[:, 3]; pos = dn > 1e-12; tmax[pos] = np.minimum(tmax[pos], (h - s * c0[3]) / dn[pos])
Bd = c0 + D * tmax[:, None] * (1 - 1e-9); S = np.vstack([Bd, Z[:NB // 4]])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def maxcell(V):
    cl = np.argmax(S @ V.T, 1); m = 0.0
    for k in range(5):
        Y = S[cl == k]
        if len(Y) > 1: m = max(m, float(np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1).max())))
    return m
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def pole(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
def polish(V, starts=8):          # SLSQP: max |x - y|^2 over x, y in L ∩ C_k, from the farthest sample pairs of each cell
    cl = np.argmax(S @ V.T, 1); best = 0.0
    for k in range(5):
        Y = S[cl == k]
        if len(Y) < 2: continue
        Dm = ((Y[:, None] - Y[None]) ** 2).sum(-1); idx = np.dstack(np.unravel_index(np.argsort(-Dm, axis=None)[:2 * starts:2], Dm.shape))[0]
        cons = []
        for o in (0, 4):
            for c, rr in balls: cons.append({'type': 'ineq', 'fun': (lambda z, o=o, c=c, rr=rr: rr - ((z[o:o + 4] - c) ** 2).sum())})
            cons.append({'type': 'ineq', 'fun': (lambda z, o=o: hi - z[o + 3])}); cons.append({'type': 'ineq', 'fun': (lambda z, o=o: z[o + 3] - lo)})
            for j in range(5):
                if j != k: cons.append({'type': 'ineq', 'fun': (lambda z, o=o, j=j: z[o:o + 4] @ (V[k] - V[j]))})
        for i1, i2 in idx:
            z0 = np.r_[Y[i1], Y[i2]]
            res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            z = res.x
            if min(c['fun'](z) for c in cons) > -1e-9: best = max(best, float(np.sqrt(((z[:4] - z[4:]) ** 2).sum())))
            best = max(best, float(np.sqrt(((z0[:4] - z0[4:]) ** 2).sum())))
    return best
Mx = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(Mx); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
vals = np.array([maxcell(V5 @ h.T) for h in H]); i0 = int(np.argmin(vals)); iu = np.triu_indices(4, 1)
def f(w, h0=H[i0]):
    A = np.zeros((4, 4)); A[iu] = w; return maxcell(V5 @ (expm(A - A.T) @ h0).T)
res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 600, 'xatol': 1e-5, 'fatol': 1e-6})
order = np.argsort(vals)[:10]; pol = [(polish(V5 @ H[i].T), i) for i in order]
A = np.zeros((4, 4)); A[iu] = res.x; Vnm = V5 @ (expm(A - A.T) @ H[i0]).T
print(json.dumps({'file': sys.argv[1].split('/')[-1], 'p_plus_x4': round(hi, 3), 'p_minus_x4': round(lo, 3), 'sample': len(S),
                  'pole_plus_sample/polished': [round(maxcell(pole(1)), 4), round(polish(pole(1)), 4)], 'pole_minus_sample/polished': [round(maxcell(pole(-1)), 4), round(polish(pole(-1)), 4)],
                  'best10_random_fans_polished': sorted(round(p, 4) for p, _ in pol)[:5], 'NM_fan_sample/polished': [round(float(res.fun), 4), round(polish(Vnm), 4)]}), flush=True)
