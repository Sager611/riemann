#!/usr/bin/env python3
"""cex4: does a 5-colouring (S, col) of a sample of the crux body extend? Greedy extension over NC random points of Omega
(boundary rays + interior), most constrained first, at threshold t (a point fits a class if all its members are < t away).
Reports failures (points that fit no class).  Usage: ext_check.py S.npy col.npy t NC SEED [BODY]"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from body_cegar import body
S = np.load(sys.argv[1]).astype(np.float64); col = np.load(sys.argv[2]); t = float(sys.argv[3]); NC = int(sys.argv[4]); seed = int(sys.argv[5])
spec = sys.argv[6] if len(sys.argv) > 6 else 'EQ:1/3'; r, P, CU = body(spec); R = np.sqrt(r); rng = np.random.default_rng(seed)
def ray(d):
    s = np.full(len(d), R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    for c in CU:
        dn = d @ c[:4]; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c[4] / dn[pos])
    return d * s[:, None] * (1 - 1e-12)
d = rng.normal(size=(NC, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); X = ray(d)
X[NC // 2:] *= rng.uniform(0.85, 1.0, size=(NC - NC // 2, 1)) ** 0.5          # half of them slightly inside
M = np.zeros((NC, 5), np.float32)
for k in range(5):
    Y = S[col == k]
    for i0 in range(0, NC, 2000):
        Xi = X[i0:i0 + 2000]; D2 = (Xi * Xi).sum(1)[:, None] + (Y * Y).sum(1)[None] - 2 * Xi @ Y.T
        M[i0:i0 + 2000, k] = np.sqrt(np.maximum(D2, 0)).max(1)
G = M.min(1); order = np.argsort(-G); fails = 0; worst = []
for o in order.tolist():
    ok = np.flatnonzero(M[o] < t)
    if len(ok) == 0:
        fails += 1; worst.append(float(M[o].min())); continue
    k = ok[np.argmin(M[o, ok])]
    M[:, k] = np.maximum(M[:, k], np.sqrt(((X - X[o]) ** 2).sum(1)).astype(np.float32))
print(json.dumps({'t': t, 'NC': NC, 'initial_max_g': round(float(G.max()), 5), 'fails': fails, 'worst_fail_g': round(max(worst), 5) if worst else None}))
