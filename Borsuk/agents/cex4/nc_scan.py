#!/usr/bin/env python3
"""cex4: NC(β) misfit scan for an arbitrary finite crux configuration X at radius^2 r (forced cells: x̂ if |x| = sqrt r, x − z for every
unit pair (x, z)).  For each β (grid), blocked iff some x has a forced-cell vertex outside every O_k(β) (sound: the body's N(x) contains
the vertices).  Reports min over β of max_x depth (degrees; > 0 everywhere = every β blocked) and the blocked fraction.
Usage: nc_scan.py CONF.npy r [STEP_DEG] [TOL]     (CONF rows: contacts first (3), then other points; or a .npy saved by odd_cap.py)"""
import sys, itertools, numpy as np
f, r_ = sys.argv[1], float(sys.argv[2]); STEP = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0; TOL = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-7
import os
R = np.sqrt(r_); EPS = float(os.environ.get('EPSDEG', np.degrees(np.arccos(np.sqrt(5 / 6))))); CAP = float(os.environ.get('CAPDEG', '65.9'))
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
Z = np.load(f)
if Z.ndim == 1:          # odd_cap.py parameter vector: poles + crown directions + t
    M = (len(Z) - 1) // 16; Y = Z[:4 * M].reshape(M, 4); V = Z[4 * M:4 * M + 12 * M].reshape(M, 3, 4); V = V / np.linalg.norm(V, axis=2, keepdims=True)
    X = np.vstack([CT, Y, (Y[:, None, :] + V).reshape(-1, 4)])
else: X = Z[:, :4]
n = len(X); D2 = ((X[:, None] - X[None]) ** 2).sum(2); nx = (X * X).sum(1)
print('points', n, 'max dist %.9f' % np.sqrt(D2.max()), 'max norm^2 - r = %.2e' % (nx.max() - r_))
W = []
for i in range(n):
    w = []
    if abs(nx[i] - r_) < TOL: w.append(X[i] / np.sqrt(nx[i]))
    for j in np.flatnonzero(np.abs(D2[i] - 1) < TOL): w.append(X[i] - X[j])
    W.append(np.array([u / np.linalg.norm(u) for u in w]) if w else np.zeros((0, 4)))
def frame(be):
    t3 = np.deg2rad(90 + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V5 = np.zeros((5, 4)); V5[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(t3), np.sin(t3)]; V5[:3, 2:] = c
    V5[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V5[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V5
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def pn(V5, k, U):
    G = -np.delete(V5, k, 0); best = np.zeros(len(U)); done = (U @ G.T <= 1e-14).all(1)
    for S in SUBS:
        GS = G[list(S)]; lam = U @ np.linalg.solve(GS @ GS.T, GS).T; Pr = lam @ GS; Rr = U - Pr
        oth = [j for j in range(4) if j not in S]; ok = (lam >= -1e-12).all(1) & ~done
        if oth: ok &= (Rr @ G[oth].T <= 1e-10).all(1)
        best[ok] = np.linalg.norm(Pr[ok], axis=1); done |= ok
    return best
allW = np.vstack([w for w in W if len(w)]); own = np.concatenate([[i] * len(w) for i, w in enumerate(W) if len(w)])
capang = np.degrees(np.arccos(np.clip(allW @ PH.T, -1, 1)))
vals = []; who = []
for be in np.radians(np.arange(0, 360, STEP)):
    V5 = frame(be); sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(V5, k, allW), -1, 1))) for k in range(5)], 1)
    sl[:, :3] = np.maximum(sl[:, :3], CAP - capang)
    # per point: depth_k = max over its vertices of (-slack_k); point depth = min_k depth_k
    dep = np.full((n, 5), -1e9); np.maximum.at(dep, own, -sl); pd = dep.min(1)
    vals.append(pd.max()); who.append(int(pd.argmax()))
vals = np.array(vals); print('min over β of max_x depth = %.4f deg at β = %.1f ; blocked fraction %.3f ; blocking points %s' % (vals.min(), np.argmin(vals) * STEP, (vals > 0).mean(), sorted(set(who))))
