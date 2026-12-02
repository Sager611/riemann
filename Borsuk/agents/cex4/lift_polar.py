#!/usr/bin/env python3
"""cex4: lift a deformed-polar configuration (g_i, a_i) for N(p), (c_j, b_j) for N(q) to actual crux points and verify
admissibility (diam <= 1, inside Omega_3) and the edges.  Contacts: crux convention (p, q, r at 90, 210, 330 deg in the
x1x2-plane, R^2 = 1/3); b-plane = (x3, x4).  y in N(p): A = A^r, 1/A = 1 + (|g|^2/2 + 3a^2)/(1 - 3a), delta = aA,
mu = (-delta, 1 + 2delta - A, A - delta) for (p, q, r), nu = A g, b = nu/sqrt2.  z in N(q): same with c -> nu = -A c,
mu = (1 + 2delta - A, -delta, A - delta).  Usage: lift_polar.py JSON_LINE_FILE"""
import sys, json, numpy as np
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def lift(v, a, side):
    v = np.asarray(v, float); n2 = v @ v
    if a >= 1 / 3: return None
    A = 1 / (1 + (n2 / 2 + 3 * a * a) / (1 - 3 * a)); d = a * A
    mu = np.array([-d, 1 + 2 * d - A, A - d]) if side == 'p' else np.array([1 + 2 * d - A, -d, A - d])
    nu = A * v if side == 'p' else -A * v
    x = np.r_[mu @ P2, nu / np.sqrt(2)]
    return x, mu, d
J = json.loads(open(sys.argv[1]).read().strip().splitlines()[-1])
Y = [lift(g, a, 'p') for g, a in zip(J['g'], J['a'])]; Z = [lift(c, b, 'q') for c, b in zip(J['c'], J['b'])]
X = np.vstack([P] + [y[0][None] for y in Y] + [z[0][None] for z in Z])
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); n = len(X); m = len(Y)
print('max |x|^2 - 1/3: %.3e' % ((X * X).sum(1).max() - 1 / 3), ' max distance: %.12f' % D.max())
print('y to p distances:', np.round(D[0, 3:3 + m], 12).tolist(), ' z to q:', np.round(D[1, 3 + m:], 12).tolist())
print('edges y_i z_i:', np.round([D[3 + i, 3 + m + i] for i in range(m)], 12).tolist())
viol = [(i, j, round(float(D[i, j]), 6)) for i in range(n) for j in range(i + 1, n) if D[i, j] > 1 + 1e-9]
print('pairs > 1:', viol[:10], 'count', len(viol))
print('depths y:', [round(float(y[2]), 4) for y in Y], ' z:', [round(float(z[2]), 4) for z in Z])
np.save(sys.argv[1].replace('.out', '_X.npy'), X)
