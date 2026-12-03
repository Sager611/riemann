"""freeapex.py — union-bound statistics with a FREE apex (agent open5). NUMERICAL.
For Haar-random rotations Q: (a) central apex (b = 0): bad cells as in low5's rotmeasure5.py (E_bad, P_good);
(b) free apex: search offsets b (apex c, b_t = -<c, Q u_t>) so that no cell holds a far pair (|x - y| >= T). By Theorem KKM (KKM.md) the
free-apex rule fails for Q iff X holds a blocking set (<= 10 points) for Q. P_bad_free_upper is an UPPER bound on P(Q fails with a free
apex): a Q counts as failing only if the heuristic search (Nelder-Mead from b = 0 and random starts on the max far-pair depth)
finds no good apex.  Usage: freeapex.py NROT seed T set.json|set.npy [...]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
NROT = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); T = float(sys.argv[3])
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)

def haar():
    M = rng.normal(size=(4, 4)); Q, R = np.linalg.qr(M); return Q * np.sign(np.diag(R))

def loadX(f):
    if f.endswith('.npy'): return np.load(f)[:, :4]
    D = json.load(open(f)); P = np.array([[float(Fr(t)) for t in p] for p in D['contacts']])
    if 'SCALE' in D: Y = np.array(D['points'], float) / D['SCALE']
    else: Y = np.array([[float(Fr(t)) for t in p] for p in D['points']])
    return np.vstack([P, Y])

def depth(S, b, I, J):
    """max over far pairs of the joint depth of the pair inside a common cell (< 0: every far pair split)."""
    Sb = S + b; c = np.argmax(Sb, 1); top = Sb[np.arange(len(Sb)), c]
    Sb2 = Sb.copy(); Sb2[np.arange(len(Sb)), c] = -np.inf; marg = top - Sb2.max(1)
    same = c[I] == c[J]
    if not same.any(): return -1.0, 0
    d = np.minimum(marg[I], marg[J])[same]
    return float(d.max()), int(len(np.unique(c[I][same])))

for f in sys.argv[4:]:
    X = loadX(f); n = len(X)
    G = X @ X.T; nx = np.diag(G); D2 = nx[:, None] + nx[None] - 2 * G
    I, J = np.nonzero(np.triu(D2 >= T * T, 1))
    bad0 = 0; nbad0 = 0; badfree = 0; shifts = []; hist = {}
    for k in range(NROT):
        V = V5 @ haar().T
        S = X @ V.T
        d0, nb = depth(S, np.zeros(5), I, J)
        if nb == 0: continue
        bad0 += 1; nbad0 += nb; hist.setdefault(nb, [0, 0]); hist[nb][0] += 1
        best = None
        for st in range(4):
            x0 = np.zeros(4) if st == 0 else rng.normal(scale=0.03, size=4)
            res = minimize(lambda z: depth(S, np.r_[0.0, z], I, J)[0], x0, method='Nelder-Mead',
                           options={'maxfev': 400, 'xatol': 1e-7, 'fatol': 1e-10, 'initial_simplex': x0 + 0.02 * np.vstack([np.zeros(4), np.eye(4)])})
            if best is None or res.fun < best.fun: best = res
            if best.fun < 0: break
        if best.fun >= 0: badfree += 1; hist[nb][1] += 1
        else:
            b = np.r_[0.0, best.x]; c = -np.linalg.lstsq(V, b - b.mean(), rcond=None)[0]; shifts.append(float(np.linalg.norm(c)))
    print(json.dumps({'set': f.split('/')[-1], 'n': n, 'T': T, 'far_pairs': int(len(I)), 'NROT': NROT,
                      'E_bad_central': round(nbad0 / NROT, 4), 'P_bad_central': round(bad0 / NROT, 4),
                      'P_bad_free_upper': round(badfree / NROT, 4), 'by_nbad_central': {str(k): v for k, v in sorted(hist.items())},
                      'apex_shift_median': round(float(np.median(shifts)), 4) if shifts else None,
                      'apex_shift_max': round(float(np.max(shifts)), 4) if shifts else None}), flush=True)
