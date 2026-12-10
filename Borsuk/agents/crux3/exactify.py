#!/usr/bin/env python3
"""exactify.py (agent crux3): export an Open4 adversary set as an EXACT admissible set for the UB agent.
Input: float set (npy; the configuration's 4 contacts first, as written by ub4.py/dcegar.py).  Exact contacts: crux4 | neardeg |
body:<json>:<p/q> (rational points of the sphere |q|^2 = R^2 in the contacts' hyperplane, as in cert4u.py); other points shrunk by
1 - 1e-7 toward the circumcentre 0 and rounded to 1/(3*10^16).  Exact checks (Fractions): contacts on the sphere with positive weights,
non-contact points strictly inside B(0, R), all distances <= 1 (contacts included) => an exact finite set in the Open4 regime (only the
contacts lie on the sphere, so no 3-contact representation).  Then E_T and P_good on a Haar sample (seeded) for the listed T.
Output JSON: {config, R2, contacts, points (strings), checks, E: {T: value}, haar: n, seed}.
Usage: exactify.py SET.npy CONF OUT.json T1,T2,... [NHAAR]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, numpy as np
from fractions import Fraction as Fr
sys.argv_saved = list(sys.argv)
Y = np.load(sys.argv[1])[:, :4]; CONF = sys.argv[2]; OUT = sys.argv[3]; Ts = [float(t) for t in sys.argv[4].split(',')]
NH = int(sys.argv[5]) if len(sys.argv) > 5 else 20000
# reuse cert4u's exact contact construction
src = open('Borsuk/agents/crux3/cert4u.py').read()
head = src.split("Qf = np.array")[0]
g = {'__name__': 'cert4u_head'}
sys.argv = ['cert4u.py', sys.argv_saved[1], CONF, '1', '1', (_paths_os.path.join(_paths_tmp(), 'crux3_exactify'))]
exec(compile(head, 'cert4u_head', 'exec'), g)
Q, R2, lam = g['Q'], g['R2'], g['lam']
Qf = np.array([[float(c) for c in q] for q in Q]); Dn = 3 * 10 ** 16; pts = [list(q) for q in Q]
for y in Y:
    if np.min(np.linalg.norm(Qf - y, axis=1)) < 1e-6: continue
    pts.append([Fr(int(round(float(v) * (1 - 1e-7) * Dn)), Dn) for v in y])
n = len(pts); d2 = lambda x, y: sum((a - b) ** 2 for a, b in zip(x, y))
assert all(sum(c * c for c in x) < R2 for x in pts[4:]), 'point not strictly inside'
assert all(d2(pts[i], pts[j]) <= 1 for i in range(n) for j in range(i + 1, n)), 'diameter > 1'
assert all(l > 0 for l in lam)
X = np.array([[float(c) for c in x] for x in pts])
rng = np.random.default_rng(12345)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
CL = np.vstack([np.argmax(np.einsum('pd,nkd->pnk', X[s:s + 200].astype(np.float32), DIRS), 2).astype(np.int8) for s in range(0, n, 200)])
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); E = {}
for T in Ts:
    I, J = np.nonzero(np.triu(D >= T, 1)); bad = np.zeros((NH, 5), bool)
    for s in range(0, len(I), 3000):
        same = CL[I[s:s + 3000]] == CL[J[s:s + 3000]]
        for k in range(5): bad[:, k] |= np.any(same & (CL[I[s:s + 3000]] == k), 0)
    E[str(T)] = {'E': round(float(bad.sum(1).mean()), 4), 'P_good': round(float((~bad.any(1)).mean()), 4), 'far_pairs': int(len(I))}
res = {'config': CONF, 'R2': str(R2), 'weights': [float(l) for l in lam], 'n_points': n,
       'checks': 'exact: contacts on the sphere |q|^2 = R2 with positive barycentric weights for 0; other points strictly inside; all distances <= 1 (Open4 regime: smallest ball B(0,R), 4-contact representation, no 3-contact representation)',
       'E': E, 'haar': NH, 'haar_seed': 12345, 'fan': 'central simplex fan at 0, closed cells argmax <x, Q v_k>, v_k regular simplex',
       'contacts': [[str(c) for c in q] for q in Q], 'points': [[str(c) for c in x] for x in pts]}
json.dump(res, open(OUT, 'w')); print(json.dumps({k: res[k] for k in ('config', 'R2', 'n_points', 'E')}), flush=True)
