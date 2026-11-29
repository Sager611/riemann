#!/usr/bin/env python3
"""Robust test: closed K-colouring of S^3 with no monochromatic pair at angle exactly THETA (pairs at other angles allowed).
Greedy net, sampled cell radii (x INFL); edge (p,q) iff THETA lies in [ang(p,q) - rho_p - rho_q, ang(p,q) + rho_p + rho_q].
A proper colouring gives the cover 'colour of the nearest net point' (if the radii are true bounds), hence every finite
spherical set in R^4 with diametral angle THETA is K-colourable.  Usage: s3_angle_col.py THETA_DEG N K INFL ITERS SEED"""
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
th, N, K, INFL, ITERS, seed = np.radians(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
def rnd(m):
    z = rng.normal(size=(m, 4)); return z / np.linalg.norm(z, axis=1, keepdims=True)
pool = rnd(20 * N); sel = [0]; best = pool @ pool[0]
for t in range(N - 1):
    i = int(np.argmin(best)); sel.append(i); best = np.maximum(best, pool @ pool[i])
Z = pool[sel]; test = rnd(30 * N); rho = np.zeros(N)
for a in range(0, len(test), 2000):
    O = test[a:a + 2000] @ Z.T; j = O.argmax(1); np.maximum.at(rho, j, np.arccos(np.clip(O[np.arange(len(j)), j], -1, 1)))
rho *= INFL; U = []; V = []
for a in range(0, N, 256):
    A = np.arccos(np.clip(Z[a:a + 256] @ Z.T, -1, 1)); r = rho[a:a + 256, None] + rho[None, :]
    ii, jj = np.nonzero((A - r <= th) & (A + r >= th)); m = jj > ii + a; U.append(ii[m] + a); V.append(jj[m])
U = np.concatenate(U).astype(np.int32); V = np.concatenate(V).astype(np.int32)
out = {'theta': float(sys.argv[1]), 'N': N, 'K': K, 'rho_max_deg': round(float(np.degrees(rho.max())), 2), 'edges': int(len(U)), 'avgdeg': round(2 * len(U) / N, 1)}
bc = None
for sd in range(1, 4):
    c, conf = colour_tabu(N, U, V, K, iters=ITERS * sd, seed=sd, init=bc)
    out['conf%d' % sd] = int(conf)
    if bc is None or conf < bconf: bc, bconf = c, conf
    if conf == 0: break
print(json.dumps(out), flush=True)
