#!/usr/bin/env python3
"""complete_check.py - can a dense-shadow neighbour configuration belong to a COMPLETE body (agent crux)?
For each contact v, N(v) must contain the planar fan F_v (directions in the contact plane within 30 deg of v/|v|) and the
normals v - y of the given neighbours y; N(v) is convex, so it contains the cone over all of them.  Sample unit vectors of
that cone, form the partners v - u (all in K for a complete body), and report the largest distance between partners of
different contacts (> 1 = impossible for a complete body).  Usage: complete_check.py SEED.npy NSAMP SEED [MINDENSE]"""
import sys, numpy as np
X = np.load(sys.argv[1]); NS = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
R = np.sqrt(1 / 3); P = X[:3]
def gens(k):
    pk = P[k]; ph = pk / np.linalg.norm(pk); t = np.r_[-ph[1], ph[0], 0, 0]
    fan = [np.cos(a) * ph + np.sin(a) * t for a in np.radians(np.linspace(-30, 30, 7))]
    nb = [pk - y for y in X[3:] if abs(np.sum((y - pk) ** 2) - 1) < 1e-9]
    return np.array(fan + nb), len(nb)
parts = []
for k in range(3):
    G, m = gens(k)
    W = rng.dirichlet(np.ones(len(G)) * 0.3, size=NS) @ G; W /= np.linalg.norm(W, axis=1, keepdims=True)
    parts.append(P[k] - W)
    print('contact', k, 'neighbour normals', m, 'cone samples', NS, 'max |partner| %.4f (R = %.4f)' % (np.max(np.linalg.norm(P[k] - W, axis=1)), R))
worst = 0
for a in range(3):
    for b in range(a + 1, 3):
        D = np.sqrt(np.max(np.sum((parts[a][:, None] - parts[b][None]) ** 2, 2)))
        print('max distance partners(%d) - partners(%d): %.4f' % (a, b, D)); worst = max(worst, D)
print('VERDICT:', 'impossible for a complete body' if worst > 1 + 1e-9 else 'compatible on samples')
