#!/usr/bin/env python3
"""Robust K-colouring test for projective spaces (CP^{k-1} if FIELD=C, RP^{k-1} if FIELD=R).
Greedy net p_1..p_N; local cell radii rho_p (Fubini-Study, estimated from a pool, inflated by INFL).  Edge (p,q) iff
d(p,q) + rho_p + rho_q > pi/2.  A proper K-colouring gives the continuum K-cover 'colour of the nearest net point', whose
parts contain no orthogonal pair (if the radii are true bounds): positive margin, so Borsuk holds for this projector set.
Usage: cp2_robust.py FIELD k N K INFL ITERS SEED [POOLMULT]"""
import os as _paths_os
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
field, k, N, K, INFL, ITERS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
PM = int(sys.argv[8]) if len(sys.argv) > 8 else 20
rng = np.random.default_rng(seed); cplx = field == 'C'
def rnd(m):
    z = rng.normal(size=(m, k)) + (1j * rng.normal(size=(m, k)) if cplx else 0); return z / np.linalg.norm(z, axis=1, keepdims=True)
pool = rnd(PM * N); t0 = time.time()
sel = [0]; best = np.abs(pool @ pool[0].conj())
for t in range(N - 1):
    i = int(np.argmin(best)); sel.append(i); best = np.maximum(best, np.abs(pool @ pool[i].conj()))
Z = pool[sel].copy()
# assign a fresh test pool to nearest net points; local radii
test = rnd(PM * N); rho = np.zeros(N)
for a in range(0, len(test), 2000):
    O = np.abs(test[a:a + 2000] @ Z.conj().T); j = O.argmax(1); d = np.arccos(np.clip(O[np.arange(len(j)), j], 0, 1))
    np.maximum.at(rho, j, d)
rho *= INFL; R = float(rho.max())
U = []; V = []
for a in range(0, N, 256):
    O = np.abs(Z[a:a + 256] @ Z.conj().T); th = np.sin(np.minimum(rho[a:a + 256, None] + rho[None, :], np.pi / 2))
    ii, jj = np.nonzero(O < th); m = jj > ii + a; U.append((ii[m] + a).astype(np.int32)); V.append(jj[m].astype(np.int32))
U = np.concatenate(U); V = np.concatenate(V)
init = None
if cplx and k == 3 and K == 9:
    w = np.exp(2j * np.pi / 3); S = []
    for a_ in range(3):
        S += [np.array([0, 1, -w ** a_]), np.array([-w ** a_, 0, 1]), np.array([1, -w ** a_, 0])]
    S = np.array(S) / np.sqrt(2); init = np.abs(Z @ S.conj().T).argmax(1).astype(np.int32)
    conf0 = int(np.sum(init[U] == init[V]))
else: conf0 = -1
res = {'field': field, 'k': k, 'N': N, 'K': K, 'infl': INFL, 'rho_max': round(R, 4), 'rho_med': round(float(np.median(rho)), 4),
       'eps_uniform': round(float(np.sin(2 * R) ** 2), 4), 'edges': int(len(U)), 'sic_conf': conf0, 'prep_s': round(time.time() - t0, 1)}
print(json.dumps(res), flush=True)
bestc = None
for sd in range(1, 6):
    c, conf = colour_tabu(N, U, V, K, iters=ITERS * sd, seed=sd, init=(init if (init is not None and sd % 2 == 1) else (bestc if bestc is not None else None)))
    print(json.dumps({'seed': sd, 'iters': ITERS * sd, 'conf': int(conf)}), flush=True)
    if bestc is None or conf < bestconf: bestc, bestconf = c, conf
    if conf == 0:
        np.save((_paths_os.environ.get('RIEMANN_PATH_C791FB0D96', 'input-c791fb0d96-%s-%d-%d-%d')) % (field, k, N, seed), np.c_[Z.real, Z.imag, rho, c]); break
