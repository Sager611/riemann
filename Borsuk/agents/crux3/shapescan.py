#!/usr/bin/env python3
"""shapescan.py (agent crux3): random four-contact shapes in the upper Open4 row for the UB(1) adversary scan.  Random squared edges in
[0.84, 1]; keep configurations whose circumradius^2 lies in [rlo, rhi], circumcentre strictly inside (weights >= 0.05), then apply a
homothety to an exact rational R^2 = round(r, 3) (edges stay <= 1 after shrinking).  Writes out/body4_scan_<k>.json and prints the list.
Usage: shapescan.py N rlo rhi SEED"""
import sys, json, numpy as np
N, rlo, rhi, seed = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
def build(q):
    D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G)
    if w[0] < -1e-9 or np.sum(w > 1e-9) != 3: return None
    X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0)); A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2)
    c = np.linalg.solve(A, b); X = X - c; r = float(np.mean(np.sum(X ** 2, 1)))
    M = np.vstack([X.T, np.ones(4)]); lam = np.linalg.solve(M, np.r_[0, 0, 0, 1.0])
    return np.c_[X, np.zeros(4)], r, lam
out = []; k = 0; tries = 0
while k < N and tries < 200000:
    tries += 1; q = rng.uniform(0.84, 1.0, 6); res = build(q)
    if res is None: continue
    P, r, lam = res
    if not (rlo <= r <= rhi) or lam.min() < 0.05: continue
    r3 = round(r, 3); 
    if r3 > r: r3 -= 0.001
    P = P * np.sqrt(r3 / r); name = 'Borsuk/agents/crux3/out/body4_scan_%d_%d.json' % (seed, k)
    json.dump({'r': r3, 'P': P.tolist(), 'q2': q.tolist(), 'lam': lam.tolist()}, open(name, 'w'))
    out.append({'file': name, 'R2': '%d/1000' % round(r3 * 1000), 'edges2': [round(v, 4) for v in q * r3 / r], 'lam': [round(v, 3) for v in lam]}); k += 1
print(json.dumps(out))
