#!/usr/bin/env python3
"""snap7 affsnap: numerical probe of AFFINE SNAP maps at the regular top of row m (unit regular simplex contacts p_1..p_m, R^2 = top(m)).
phi(x) = o_F + bF*u_F + bW*w + (a*h + c)*e, where for x - o_F = u_F + w + h e: u_F in span(F - o_F), w orthogonal to span(Delta), e unit normal
of aff F (towards p_m). K is any set in Omega = B(o, R) cap_i B(p_i, 1). Requirements: phi(Omega) in B(o_F, R'), |p - phi(x)| <= 1 for p in F.
Then K' = phi(K) cup F is a row-(m-1) set and t(K) <= t(J)/min(a, bF, bW). SNAP = the case a = bF = bW = 1 - eps*.
Numerical (sampled Omega). Usage: affsnap.py m NSAMP"""
import sys, numpy as np
from scipy.optimize import minimize
m = int(sys.argv[1]); NS = int(sys.argv[2]); rng = np.random.default_rng(0)
r = (m - 1) / (2 * m); R = np.sqrt(r)
E = np.eye(m) - 1.0 / m; U, s, Vt = np.linalg.svd(E); P = U[:, :m - 1] * s[:m - 1]; P *= R / np.linalg.norm(P, axis=1)[:, None]
D = m - 1                                  # span of Delta has dim m-1; complement direction(s) w: use one extra coordinate (norm only matters)
P = np.c_[P, np.zeros(m)]                  # ambient R^m: span(Delta) + 1 extra axis for w
F = P[:m - 1]; pm = P[m - 1]; oF = F.mean(0); e = (pm - oF) / np.linalg.norm(pm - oF); d = np.linalg.norm(oF)  # o = 0
Rp = np.sqrt(r - d * d)
# sample Omega: random points in the ball, keep those within 1 of all contacts; plus boundary-heavy samples
X = rng.normal(size=(NS, m)); X *= (R * rng.uniform(0, 1, NS) ** (1 / m) / np.linalg.norm(X, axis=1))[:, None]
Y = rng.normal(size=(NS, m)); Y *= (R / np.linalg.norm(Y, axis=1))[:, None]
Z = np.vstack([X, Y, P])
ok = (np.sqrt(((Z[:, None, :] - P[None]) ** 2).sum(-1)) <= 1 + 1e-12).all(1)
Z = Z[ok]
rel = Z - oF; h = rel @ e; uw = rel - h[:, None] * e
# split uw into F-plane part and w part: F-plane = span(F - oF); w = last coordinate
BF = np.linalg.qr((F - oF).T)[0][:, :m - 2]          # orthonormal basis of span(F - oF) (dim m-2)
uF = uw @ BF; w = uw[:, -1]                           # coordinates
FpF = (F - oF) @ BF                                   # F points in the F-plane coordinates
def viol(params):
    a, bF, bW, c = params
    hh = a * h + c
    ball = (bF ** 2) * (uF ** 2).sum(1) + (bW * w) ** 2 + hh ** 2 - Rp ** 2
    fd = max((((FpF[j] - bF * uF) ** 2).sum(1) + (bW * w) ** 2 + hh ** 2 - 1).max() for j in range(m - 1))
    return max(ball.max(), fd)
# SNAP baseline
t = d + np.sqrt(1 - r + d * d); eps = (d + R - Rp) / (R + t); lam = 1 - eps
print('m=%d: |Omega sample| = %d; SNAP lam = %.6f, baseline violation %.2e' % (m, len(Z), lam, viol([lam, lam, lam, -eps * (t - d)])))
best = None
for a0 in np.linspace(0.5, 1, 11):
    for b0 in np.linspace(0.8, 1, 9):
        def negobj(z): return -min(z[0], z[1], z[2])
        cons = [{'type': 'ineq', 'fun': lambda z: -viol(z)}]
        res = minimize(negobj, [a0, b0, b0, -0.05], constraints=cons, method='SLSQP', bounds=[(0.1, 1), (0.1, 1), (0.1, 1), (-1, 1)], options={'maxiter': 400})
        z = res.x
        if viol(z) <= 1e-9:
            val = min(z[0], z[1], z[2])
            if best is None or val > best[0]: best = (val, z)
print('best affine: min(a, bF, bW) = %.6f at a, bF, bW, c = %s' % (best[0], np.round(best[1], 6)))
