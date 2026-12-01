#!/usr/bin/env python3
"""P7: SDP (Gram) relaxation of max |x - y|^2 over x, y in the contact cone C_1 of the outer body, for fixed weights lam and r.
Gram G of (p_1..p_5, x, y) (7 x 7 PSD; rank condition dropped): G_ii = r (contacts), |p_i - p_j|^2 <= 1,
sum_i lam_i G_ik = 0 (all k), |x|^2 <= r, |x - p_j|^2 <= 1, <x, p_1 - p_j> >= 0 (same for y).  Usage: p7_sdp.py R LAM1..LAM5"""
import sys, numpy as np, cvxpy as cp
r = float(sys.argv[1]); lam = np.array([float(v) for v in sys.argv[2:7]]); lam /= lam.sum()
G = cp.Variable((7, 7), PSD=True)
d = lambda a, b: G[a, a] + G[b, b] - 2 * G[a, b]
X, Y = 5, 6
cons = [G[i, i] == r for i in range(5)]
cons += [d(i, j) <= 1 for i in range(5) for j in range(i + 1, 5)]
cons += [sum(lam[i] * G[i, k] for i in range(5)) == 0 for k in range(7)]
for z in (X, Y):
    cons += [G[z, z] <= r] + [d(z, j) <= 1 for j in range(5)] + [G[z, 0] - G[z, j] >= 0 for j in range(1, 5)]
prob = cp.Problem(cp.Maximize(d(X, Y)), cons)
prob.solve(solver=cp.CLARABEL)
Gv = G.value; ev = np.linalg.eigvalsh(Gv)
print('r %.4f lam %s  SDP max |x-y| = %.5f  status %s  rank~ %d' % (r, np.round(lam, 4), np.sqrt(max(prob.value, 0)), prob.status, int((ev > 1e-6).sum())))
