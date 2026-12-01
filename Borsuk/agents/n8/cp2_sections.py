#!/usr/bin/env python3
"""Hyperplane sections of CP^2 (in R^8) = Hermitian quadrics {z : z* B z = 0}, sets in R^7 (cross-lane check for n = 7, agent n8).
Robust Voronoi colouring as in sections_sweep.py (angle metric arccos|<z,w>|; diametral = orthogonal when present).
Usage: cp2_sections.py COUNT N INFL ITERS SEED OUT"""
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
COUNT, N, INFL, ITERS, seed, OUT = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(seed); PM = 20
def sample(B, m):
    out = []; tries = 0
    while sum(len(o) for o in out) < m and tries < 50:
        tries += 1
        z = rng.normal(size=(4 * m, 3)) + 1j * rng.normal(size=(4 * m, 3)); z /= np.linalg.norm(z, axis=1, keepdims=True)
        for it in range(60):
            Bz = z @ B.T; q = np.real(np.sum(z.conj() * Bz, 1)); g = 2 * (Bz - q[:, None] * z); gg = np.real(np.sum(g.conj() * g, 1)) + 1e-300
            z = z - (q / gg)[:, None] * g; z /= np.linalg.norm(z, axis=1, keepdims=True)
        q = np.abs(np.real(np.sum(z.conj() * (z @ B.T), 1))); out.append(z[q < 1e-12])
    return np.concatenate(out)[:m]
def run(spec, B):
    t0 = time.time(); pool = sample(B, PM * N)
    sel = [0]; best = np.abs(pool @ pool[0].conj())
    for t in range(N - 1):
        i = int(np.argmin(best)); sel.append(i); best = np.maximum(best, np.abs(pool @ pool[i].conj()))
    Z = pool[sel].copy(); G = np.abs(Z @ Z.conj().T); mind = float(G.min())
    test = sample(B, PM * N); rho = np.zeros(N)
    for a in range(0, len(test), 2000):
        O = np.abs(test[a:a + 2000] @ Z.conj().T); j = O.argmax(1); d = np.arccos(np.clip(O[np.arange(len(j)), j], 0, 1))
        np.maximum.at(rho, j, d)
    rho *= INFL; TH = np.arccos(np.clip(G, 0, 1))
    ii, jj = np.nonzero(np.triu(TH + rho[:, None] + rho[None, :] >= np.pi / 2, 1)); U = ii.astype(np.int32); V = jj.astype(np.int32)
    res = {'spec': spec, 'N': N, 'min_abs_dot': round(mind, 4), 'rho_max': round(float(rho.max()), 4), 'edges': int(len(U))}
    kmin = None
    for K in range(9, 2, -1):
        ok = False
        for sd in range(1, 4):
            c, conf = colour_tabu(N, U, V, K, iters=ITERS * sd, seed=sd)
            if conf == 0: ok = True; break
        if ok: kmin = K
        else: break
    res['kmin_found'] = kmin; res['s'] = round(time.time() - t0, 1); return res
with open(OUT, 'a') as f:
    for c in range(COUNT):
        typ = c % 3
        if typ == 0: b = [1.0, float(np.exp(rng.uniform(-2, 2))), -float(np.exp(rng.uniform(-2, 2)))]   # signature (2,1)
        elif typ == 1: b = [1.0, -float(np.exp(rng.uniform(-2, 2))), 0.0]                            # (1,1,0)
        else: b = [1.0, 1.0, -1.0]                                                                   # round S^3
        B = np.diag(b).astype(complex); spec = ','.join('%.4f' % x for x in b)
        r = run(spec, B); f.write(json.dumps(r) + '\n'); f.flush(); print(json.dumps(r), flush=True)
