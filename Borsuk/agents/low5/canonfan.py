"""canonfan.py — canonical (explicit) contact-determined fans at given configurations (agent low5). NUMERICAL.
Fans: (A) farthest contact argmax <x, -p_a> (irregular, apex o); (B) regular simplex fan Procrustes-aligned to the contact directions
(u_a -> p_a/|p_a|); (C) aligned to the anti-contact directions (u_a -> -p_a/|p_a|); (D) best regular fan (fanopt) for reference if given.
Usage: canonfan.py CONF1.json [CONF2.json ...]"""
import numpy as np, sys, json
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells
from fd import cells_diam2
U5 = simplex_dirs(); U5n = U5 / np.linalg.norm(U5, axis=1, keepdims=True)
def val(P, r, Hs):
    w, _, _ = cells_diam2(P, r, Hs, None, nstart=32, iters=40, seed=23); return float(np.where(w < 0, 0, w).max())
def procrustes(A, B):  # Q with Q A_i ≈ B_i (rows)
    M = B.T @ A; U, S, Vt = np.linalg.svd(M); return U @ Vt
def proc_O4(A, B):
    Q = procrustes(A, B); return Q
for fn in sys.argv[1:]:
    J = json.load(open(fn)); P = np.array(J['P']); r = float(J['r']); ph = P / np.linalg.norm(P, axis=1, keepdims=True)
    out = {'conf': fn, 'r': r}
    out['A_farthest'] = round(val(P, r, fan_cells(-P)), 5)
    best = 9
    for sgn, name in ((1, 'B_aligned'), (-1, 'C_anti')):
        vals = []
        import itertools
        for perm in itertools.permutations(range(5)):
            Q = procrustes(U5n[list(perm)], sgn * ph); err = np.linalg.norm(U5n[list(perm)] @ Q.T - sgn * ph)
            vals.append((err, perm, Q))
        vals.sort(key=lambda t: t[0]); err, perm, Q = vals[0]
        out[name] = round(val(P, r, fan_cells(U5 @ Q.T)), 5); out[name + '_fit'] = round(err, 4)
    print(json.dumps(out), flush=True)
