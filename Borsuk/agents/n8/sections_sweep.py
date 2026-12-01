#!/usr/bin/env python3
"""Sweep of hyperplane sections Y_B of RP^3 (agent n8, class 1): for each random B of a given signature type build the robust
Voronoi graph once (see sections.py) and find the least K with a proper colouring (descending from 9).  Numerical (radii
estimated from a test pool, INFL inflation).  Usage: sections_sweep.py TYPE COUNT N INFL ITERS SEED OUT
TYPE: t22 diag(1,a,-b,-c); t31 diag(a,b,c,-1); t211 diag(1,a,-b,0); planes (n1.x)(n2.x), angle phi"""
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
TYPE, COUNT, N, INFL, ITERS, seed, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(seed); PM = 20
def sample(B, m):
    out = []; tries = 0
    while sum(len(o) for o in out) < m and tries < 50:
        tries += 1
        x = rng.normal(size=(4 * m, 4)); x /= np.linalg.norm(x, axis=1, keepdims=True)
        for it in range(60):
            Bx = x @ B; q = np.sum(x * Bx, 1); g = 2 * (Bx - q[:, None] * x); gg = np.sum(g * g, 1) + 1e-300
            x = x - (q / gg)[:, None] * g; x /= np.linalg.norm(x, axis=1, keepdims=True)
        q = np.abs(np.sum(x * (x @ B), 1)); out.append(x[q < 1e-12])
    return np.concatenate(out)[:m]
def run(spec, B):
    t0 = time.time(); pool = sample(B, PM * N)
    sel = [0]; best = np.abs(pool @ pool[0])
    for t in range(N - 1):
        i = int(np.argmin(best)); sel.append(i); best = np.maximum(best, np.abs(pool @ pool[i]))
    Z = pool[sel].copy(); G = np.abs(Z @ Z.T); mind = float(G.min())
    test = sample(B, PM * N); rho = np.zeros(N)
    for a in range(0, len(test), 2000):
        O = np.abs(test[a:a + 2000] @ Z.T); j = O.argmax(1); d = np.arccos(np.clip(O[np.arange(len(j)), j], 0, 1))
        np.maximum.at(rho, j, d)
    rho *= INFL; TH = np.arccos(np.clip(G, 0, 1))
    ii, jj = np.nonzero(np.triu(TH + rho[:, None] + rho[None, :] >= np.pi / 2, 1)); U = ii.astype(np.int32); V = jj.astype(np.int32)
    res = {'spec': spec, 'N': N, 'min_abs_dot': round(mind, 4), 'rho_max': round(float(rho.max()), 4), 'edges': int(len(U))}
    kmin = None
    for K in range(9, 3, -1):
        ok = False
        for sd in range(1, 4):
            c, conf = colour_tabu(N, U, V, K, iters=ITERS * sd, seed=sd)
            if conf == 0: ok = True; break
        if ok: kmin = K
        else: break
    res['kmin_found'] = kmin; res['s'] = round(time.time() - t0, 1)
    return res
with open(OUT, 'a') as f:
    for c in range(COUNT):
        if TYPE == 't22':
            a, b, cc = np.exp(rng.uniform(-2.3, 2.3, 3)); b4 = [1, a, -b, -cc]
        elif TYPE == 't31':
            a, b, cc = np.exp(rng.uniform(-2.3, 2.3, 3)); b4 = [a, b, cc, -1]
        elif TYPE == 't211':
            a, b = np.exp(rng.uniform(-2.3, 2.3, 2)); b4 = [1, a, -b, 0]
        if TYPE == 'planes':
            phi = rng.uniform(0.05, np.pi / 2); n1 = np.array([1.0, 0, 0, 0]); n2 = np.array([np.cos(phi), np.sin(phi), 0, 0])
            B = 0.5 * (np.outer(n1, n2) + np.outer(n2, n1)); spec = 'planes,%.4f' % phi
        else:
            B = np.diag(b4); spec = ','.join('%.4f' % t for t in b4)
        r = run(spec, B); f.write(json.dumps(r) + '\n'); f.flush(); print(json.dumps(r), flush=True)
