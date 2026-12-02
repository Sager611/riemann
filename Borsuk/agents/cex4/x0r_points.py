#!/usr/bin/env python3
"""cex4: sample the exact compact family X_0(r) = {p, q, r} ∪ S_p(r) ∪ dCap(-p^, theta_r/2) (see ub_adversaries.md §1) for other
agents' E evaluators.  Rows: 3 contacts (90/210/330 deg in the x1x2-plane, R^2 = r), then N points of S_p(r) (angle theta_r from p),
then N points of the cap sphere (angle theta_r/2 from -p^) in antipodal pairs (rows 2i, 2i+1 at distance exactly 1 in exact arithmetic).
At r = 1/3 both spheres are the contact star Sigma_p.  Prints the max pairwise distance.  Usage: x0r_points.py r N OUT.npy [SEED]"""
import sys, numpy as np
r, N, OUT = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
R = np.sqrt(r); th = 2 * np.arcsin(1 / (2 * R)); ang = np.radians([90, 210, 330])
CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]; c = -CT[0] / R
def tang(n):
    E = rng.normal(size=(n, 4)); E -= (E @ c)[:, None] * c; return E / np.linalg.norm(E, axis=1, keepdims=True)
Sp = R * (np.cos(np.pi - th) * c + np.sin(np.pi - th) * tang(N))
E = tang(N // 2); Cap = np.empty((2 * (N // 2), 4)); Cap[0::2] = R * (np.cos(th / 2) * c + np.sin(th / 2) * E); Cap[1::2] = R * (np.cos(th / 2) * c - np.sin(th / 2) * E)
X = np.vstack([CT, Sp, Cap]); np.save(OUT, X)
m = 0.0
for s in range(0, len(X), 1000):
    D2 = (X[s:s + 1000] ** 2).sum(1)[:, None] + (X ** 2).sum(1)[None] - 2 * X[s:s + 1000] @ X.T; m = max(m, D2.max())
print('r %.6f theta %.4f deg  points %d  max distance %.12f  max |x| %.12f  R %.12f' % (r, np.degrees(th), len(X), np.sqrt(m), np.linalg.norm(X, axis=1).max(), R))
