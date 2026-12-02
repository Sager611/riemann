"""lightstar.py — contact-star E_1 (quick greedy) on random five-contact configurations at fixed r, binned by λ_min (agent low5;
NUMERICAL): does the star capacity grow toward the four-contact degeneration (λ_min -> 0)? Usage: lightstar.py r NCONF seed"""
import sys, json, time, numpy as np
sys.path.insert(0, '.')
from bulkmap import sample_configs
from geom5 import bary0
r = float(sys.argv[1]); NC = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); R = np.sqrt(r); t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(1500, 4, 4)); Qs, Rs = np.linalg.qr(M); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
def cellsets(Y):
    S = np.einsum('pd,nkd->npk', Y, DIRS); return S >= S.max(2, keepdims=True) - 1e-12
def star_E1(P, steps=100, marg=1e-6):
    IC = cellsets(P); bad = np.zeros((len(DIRS), 5), bool); X = []
    for _ in range(steps):
        best = (0, None, None)
        for a in range(5):
            pa = P[a]; w = -pa / np.linalg.norm(pa)
            cth = rng.uniform(1 / (2 * R), 1, size=(500, 1)); U = rng.normal(size=(500, 4)); U -= (U @ w)[:, None] * w
            U /= np.linalg.norm(U, axis=1, keepdims=True); U = cth * w + np.sqrt(1 - cth ** 2) * U; Z = pa + U
            ok = (Z * Z).sum(1) <= r - marg
            for b in range(5):
                if b != a: ok &= ((Z - P[b]) ** 2).sum(1) <= 1 - marg
            if X: ok &= (((Z[:, None] - np.array(X)[None]) ** 2).sum(2) <= 1 - marg).all(1)
            Z = Z[ok]
            if len(Z) == 0: continue
            g = ((cellsets(Z) & IC[:, a:a + 1, :]) & ~bad[:, None, :]).sum((0, 2)); k = int(np.argmax(g))
            if g[k] > best[0]: best = (int(g[k]), a, Z[k])
        if best[1] is None: break
        a, z = best[1], best[2]; X.append(z); bad |= cellsets(z[None])[:, 0, :] & IC[:, a, :]
    return float(bad.sum(1).mean())
confs = sample_configs(r, NC, rng, batch=20000)
out = []
for P in confs:
    lm = float(bary0(P).min()); v = star_E1(P); out.append((lm, v))
    print(json.dumps({'lam_min': round(lm, 4), 'E1_quick': round(v, 4), 'sec': round(time.time() - t0)}), flush=True)
out = np.array(out)
for lo, hi in ((0, 0.05), (0.05, 0.1), (0.1, 0.15), (0.15, 0.25)):
    m = (out[:, 0] >= lo) & (out[:, 0] < hi)
    if m.any(): print(json.dumps({'lam_bin': [lo, hi], 'n': int(m.sum()), 'E1_max': round(float(out[m, 1].max()), 4), 'E1_mean': round(float(out[m, 1].mean()), 4)}))
