#!/usr/bin/env python3
"""cex4: NC(β) misfit depth of C15* pole cells, with and without the pole–pole normals (are the diametral pole triangles essential?).
dep_i(β) = min_k max_{u ∈ W_i} (−slack_k(u, β)), slack_k = max(ε* − d(u, T_k), 65.9° − ∠(u, p̂_k)) (k ≤ 2), ε* − d(u, T_k) (k = 3, 4), in degrees;
T_k = argmax cells of sym_fan.frame(0, β); a pole blocks β iff dep_i(β) > 0 (a vertex of its cell outside every O_k).
Usage: c15_variants.py"""
import itertools, numpy as np
R = 1 / np.sqrt(3); EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); CAP = 65.9
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
def frame(be):
    t3 = np.deg2rad(90 + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V = np.zeros((5, 4)); V[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(t3), np.sin(t3)]; V[:3, 2:] = c
    V[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def dist_cell(V, k, u):
    G = -np.delete(V, k, 0); best = 0.0
    if (G @ u <= 1e-14).all(): return 90.0
    for S in SUBS:
        GS = G[list(S)]; lam = np.linalg.solve(GS @ GS.T, GS @ u)
        if (lam < -1e-12).any(): continue
        pr = lam @ GS; res = u - pr; oth = [j for j in range(4) if j not in S]
        if oth and (G[oth] @ res > 1e-10).any(): continue
        best = max(best, np.linalg.norm(pr))
    return np.degrees(np.arccos(np.clip(best, -1, 1)))
B = [np.array([0, 0, np.cos(np.radians(120 * i)), np.sin(np.radians(120 * i))]) for i in range(3)]
Y = [R * b for b in B]; U = {(i, k): -PH[k] / 2 + np.sqrt(3) / 2 * B[i] for i in range(3) for k in range(3)}
def depth(W, be):
    V = frame(be); out = []
    for k in range(5):
        worst = -1e9
        for u in W:
            u = u / np.linalg.norm(u); sl = EPS - dist_cell(V, k, u)
            if k <= 2: sl = max(sl, CAP - np.degrees(np.arccos(np.clip(u @ PH[k], -1, 1))))
            worst = max(worst, -sl)
        out.append(worst)
    return min(out)
for name, withpp in (('full W_i (ŷ, crowns, pole–pole)', True), ('without pole–pole normals', False)):
    vals = []
    for be in np.radians(np.arange(0, 360, 0.5)):
        dd = []
        for i in range(3):
            W = [B[i]] + [U[(i, k)] for k in range(3)] + ([Y[i] - Y[j] for j in range(3) if j != i] if withpp else [])
            dd.append(depth(W, be))
        vals.append(max(dd))
    vals = np.array(vals); print('%-34s min over β of max_i depth = %.4f deg (β = %.1f); blocked fraction %.3f' % (name, vals.min(), np.argmin(vals) * 0.5, (vals > 0).mean()))
