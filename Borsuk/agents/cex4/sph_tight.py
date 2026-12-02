#!/usr/bin/env python3
"""Spherical tightness test (Corollary E1): for a spherical X with diametral angle theta (t = cos theta),
search, for each p in X, a virtual neighbour q (unit, <q, p> = t, <q, x> >= t for all x, q not in X) that is generic
(no x in X outside B5 and != p lies in span(p, q)); if found, colour by Theorem E and verify.  Reports per set:
N, theta, number of points p with a virtual neighbour, best margin, colouring check.
Usage: sph_tight.py OUT.jsonl FILE.npy [FILE.npy ...]"""
import sys, json, numpy as np
from scipy.optimize import minimize
out = sys.argv[1]; rng = np.random.default_rng(1)
def test(fn):
    X = np.load(fn); nr = np.linalg.norm(X, axis=1)
    if nr.max() - nr.min() > 1e-7: return {'file': fn, 'error': 'not spherical'}
    U = X / nr[:, None]; G = U @ U.T; N = len(U); t = G[np.triu_indices(N, 1)].min()
    E = [(i, j) for i in range(N) for j in range(i + 1, N) if abs(G[i, j] - t) < 1e-7]
    s = np.sqrt(1 - t * t); found = []
    for ip in range(N):
        p = U[ip]; B = np.linalg.svd(p[None])[2][1:]   # 3 x 4 orthonormal basis of p^perp
        others = np.r_[np.arange(ip), np.arange(ip + 1, N)]
        best = (-9, None)
        for k in range(12):
            w0 = rng.normal(size=3); w0 /= np.linalg.norm(w0)
            f = lambda w: -(U[others] @ (t * p + s * (B.T @ (w / np.linalg.norm(w))))).min()
            res = minimize(f, w0, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-15, 'maxiter': 4000})
            w = res.x / np.linalg.norm(res.x); q = t * p + s * (B.T @ w); g = (U[others] @ q).min() - t
            dX = np.linalg.norm(U - q, axis=1).min()
            if dX > 1e-4 and g > best[0]: best = (g, q)
        if best[0] > -1e-10: found.append((ip, best[1], best[0]))
    rec = {'file': fn, 'N': N, 'theta': round(float(np.degrees(np.arccos(t))), 4), 'E': len(E), 'n_virtual': len(found)}
    # colour with the first generic virtual edge
    for ip, q, g in found:
        p = U[ip]; m = (p + q) / 2; R = 1.0; D = 2 * np.sqrt((1 - t) / 2)   # chord length of an edge (unit sphere)
        sc = 1 / D; P_, Q_, M_, X_ = p * sc, q * sc, m * sc, U * sc        # scale so that edges have length 1
        in5 = ((X_ - M_) ** 2).sum(1) < 0.25 - 1e-12
        Bw = np.linalg.qr(np.c_[P_, Q_])[0]; Pi = np.eye(4) - Bw @ Bw.T; a = (X_ @ Pi.T) @ np.linalg.svd(Pi)[0][:, :2]
        nrm = np.linalg.norm(a, axis=1); deg = [i for i in range(N) if not in5[i] and i != ip and nrm[i] < 1e-9]
        if deg: continue
        ang = np.arctan2(a[:, 1], a[:, 0])
        for phi0 in np.linspace(0, np.pi / 2, 19)[:-1]:
            col = np.where(in5, 4, (((ang - phi0) % (2 * np.pi)) // (np.pi / 2)).astype(int)); col[ip] = 4
            bad = sum(col[i] == col[j] for i, j in E)
            if bad == 0: break
        rec.update({'used_p': ip, 'margin': float(g), 'B5': int(in5.sum()), 'monochromatic': int(bad)}); break
    return rec
with open(out, 'a') as f:
    for fn in sys.argv[2:]:
        rec = test(fn); f.write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True)
