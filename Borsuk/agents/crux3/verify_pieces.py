#!/usr/bin/env python3
"""verify_pieces.py (agent crux3): continuum check (multistart SLSQP) of a polyhedral partition from partopt.py.
Cell of piece p: {x in Omega : L_p(x) >= L_q(x) for all q}; class k = union of its pieces' cells.
Class diameter = max over piece pairs (p, p') of the class of max |x - y|, x in cell_p, y in cell_p'.  Starts: sample points.
Usage: verify_pieces.py INST.json RULE.npz NSTART [NSAMP]"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); Rz = np.load(sys.argv[2]); NST = int(sys.argv[3]); NSAMP = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
P0 = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r); rng = np.random.default_rng(5)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
W = Rz['th'].reshape(-1, 5); owner = Rz['owner']; NP = len(W)
def body(v): return np.r_[r - v @ v, 1 - np.sum((P0 - v) ** 2, 1), [c - n @ v for n, c in cuts]]
def cellc(v, p):
    L = W @ np.r_[v, 1.0]; return L[p] - np.delete(L, p)
# sample points to seed
d = rng.normal(size=(NSAMP, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(NSAMP, R)
for p in P0:
    dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
for n, c in cuts:
    dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
S = d * s[:, None] * rng.uniform(0.85, 1.0, size=(NSAMP, 1)) ** 0.25
piece = np.argmax(np.c_[S, np.ones(NSAMP)] @ W.T, 1)
res_all = {}
for k in range(5):
    pcs = [p for p in range(NP) if owner[p] == k]; best = (0.0, None, None)
    for i, p in enumerate(pcs):
        for q in pcs[i:]:
            A = S[piece == p]; B = S[piece == q]
            if len(A) == 0 or len(B) == 0: continue
            cons = [{'type': 'ineq', 'fun': lambda z, p=p, q=q: np.r_[body(z[:4]), body(z[4:]), cellc(z[:4], p), cellc(z[4:], q)]}]
            # seeds: farthest sample pairs between A and B
            DD = np.sum(A ** 2, 1)[:, None] + np.sum(B ** 2, 1)[None] - 2 * A @ B.T
            idx = np.argsort(DD.ravel())[::-1][:NST]
            for t in idx:
                a, b = divmod(int(t), len(B)); z0 = np.r_[A[a], B[b]]
                res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-13})
                if np.min(cons[0]['fun'](res.x)) > -1e-9 and -res.fun > best[0] ** 2:
                    best = (float(np.sqrt(-res.fun)), (p, q), res.x)
    res_all[k] = best[0]
    print('class', k, 'pieces', pcs, 'diam %.5f' % best[0], 'at pieces', best[1], np.round(best[2][:4], 3).tolist() if best[2] is not None else None,
          np.round(best[2][4:], 3).tolist() if best[2] is not None else None, flush=True)
print(json.dumps({'max': round(max(res_all.values()), 5), 'classes': {int(k): round(v, 5) for k, v in res_all.items()}}))
