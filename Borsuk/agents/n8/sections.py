#!/usr/bin/env python3
"""Robust K-colouring test for hyperplane sections Y_B = {[x] in RP^3 : x^T B x = 0} of external's RP^3 (agent n8, class 1).
Y_B lies in the 8-dim affine hyperplane {A : tr(AB) = 0} of trace-one Sym_4.  Diameter sqrt2 iff Y_B contains an orthogonal pair.
Net p_1..p_N (farthest point, angle metric th(x,y) = arccos|x.y|), Voronoi radii rho_p from a test pool (x INFL),
edge (p,q) iff th(p,q) + rho_p + rho_q >= pi/2.  A proper K-colouring = closed K-cover of Y_B by Voronoi unions
without orthogonal pairs (if the radii are true bounds).
Usage: sections.py 'b1,b2,b3,b4' N K INFL ITERS SEED [PM]   (B = diag(b); or 'planes,phi' for (n1.x)(n2.x)=0, angle phi between normals)"""
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
spec, N, K, INFL, ITERS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
PM = int(sys.argv[7]) if len(sys.argv) > 7 else 20
rng = np.random.default_rng(seed)
if spec.startswith('planes'):
    phi = float(spec.split(',')[1]); n1 = np.array([1.0, 0, 0, 0]); n2 = np.array([np.cos(phi), np.sin(phi), 0, 0])
    B = 0.5 * (np.outer(n1, n2) + np.outer(n2, n1))
else:
    B = np.diag([float(t) for t in spec.split(',')])
def sample(m):
    out = []
    while sum(len(o) for o in out) < m:
        x = rng.normal(size=(4 * m, 4)); x /= np.linalg.norm(x, axis=1, keepdims=True)
        for it in range(40):
            Bx = x @ B; q = np.sum(x * Bx, 1); g = 2 * (Bx - q[:, None] * x); gg = np.sum(g * g, 1) + 1e-300
            x = x - (q / gg)[:, None] * g; x /= np.linalg.norm(x, axis=1, keepdims=True)
        q = np.abs(np.sum(x * (x @ B), 1)); out.append(x[q < 1e-12])
    return np.concatenate(out)[:m]
t0 = time.time(); pool = sample(PM * N)
sel = [0]; best = np.abs(pool @ pool[0])
for t in range(N - 1):
    i = int(np.argmin(best)); sel.append(i); best = np.maximum(best, np.abs(pool @ pool[i]))
Z = pool[sel].copy()
G = np.abs(Z @ Z.T); mind = float(G.min())   # min |x.y| over the net: 0 iff (near-)orthogonal pairs exist
test = sample(PM * N); rho = np.zeros(N)
for a in range(0, len(test), 2000):
    O = np.abs(test[a:a + 2000] @ Z.T); j = O.argmax(1); d = np.arccos(np.clip(O[np.arange(len(j)), j], 0, 1))
    np.maximum.at(rho, j, d)
rho *= INFL
TH = np.arccos(np.clip(G, 0, 1))
ii, jj = np.nonzero(np.triu(TH + rho[:, None] + rho[None, :] >= np.pi / 2, 1))
U = ii.astype(np.int32); V = jj.astype(np.int32)
res = {'spec': spec, 'N': N, 'K': K, 'infl': INFL, 'min_abs_dot': round(mind, 4), 'rho_max': round(float(rho.max()), 4),
       'rho_med': round(float(np.median(rho)), 4), 'edges': int(len(U)), 'prep_s': round(time.time() - t0, 1)}
bestc = None; bestconf = None
for sd in range(1, 5):
    c, conf = colour_tabu(N, U, V, K, iters=ITERS * sd, seed=sd, init=bestc)
    if bestc is None or conf < bestconf: bestc, bestconf = c, conf
    if conf == 0: break
res['conf'] = int(bestconf); res['s'] = round(time.time() - t0, 1)
print(json.dumps(res), flush=True)
if bestconf == 0:
    np.save('Borsuk/agents/n8/out/sec_%s_%d_%d_%d.npy' % (spec.replace(',', '_'), N, K, seed), np.c_[Z, rho, bestc])
