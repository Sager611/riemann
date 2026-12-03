"""hopf_free.py — free-apex failure for ub's Hopf chord field (agent open5). NUMERICAL. Chords x, y = (R/2) i u +- u/2 (u in S^3, R^2 = 1/3)
are the explicit far pairs (the field is not an admissible set; it is ub's barrier for Lemma-M union bounds, E_1 >= 4.98). For Haar rotations
Q: central apex bad (some cell holds a chord) and free apex bad (no apex found that splits every chord; heuristic, an upper bound).
Usage: hopf_free.py NCHORD NROT SEED"""
import sys, json, numpy as np
from scipy.optimize import minimize
nc, nr, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
E5 = np.eye(5) - 0.2; U5, _, _ = np.linalg.svd(E5); V = (E5 @ U5[:, :4]); V /= np.linalg.norm(V, axis=1, keepdims=True)
u = rng.normal(size=(nc, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
iu = np.stack([-u[:, 1], u[:, 0], -u[:, 3], u[:, 2]], 1); R = 1 / np.sqrt(3)
X = np.vstack([(R / 2) * iu + u / 2, (R / 2) * iu - u / 2]); I = np.arange(nc); J = np.arange(nc) + nc
def haar():
    M = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(M); return Q * np.sign(np.diag(Rr))
def depth(S, b):
    Sb = S + b; c = np.argmax(Sb, 1); top = Sb[np.arange(len(Sb)), c]
    Sb2 = Sb.copy(); Sb2[np.arange(len(Sb)), c] = -np.inf; marg = top - Sb2.max(1)
    same = c[I] == c[J]
    if not same.any(): return -1.0, 0
    return float(np.minimum(marg[I], marg[J])[same].max()), int(len(np.unique(c[I][same])))
bad0 = 0; nb0 = 0; badf = 0
for k in range(nr):
    W = V @ haar().T; S = X @ W.T
    d0, nb = depth(S, np.zeros(5))
    if nb == 0: continue
    bad0 += 1; nb0 += nb; best = 1e9
    for st in range(4):
        x0 = np.zeros(4) if st == 0 else rng.normal(scale=0.05, size=4)
        res = minimize(lambda z: depth(S, np.r_[0.0, z])[0], x0, method='Nelder-Mead', options={'maxfev': 400, 'xatol': 1e-7, 'fatol': 1e-10, 'initial_simplex': x0 + 0.03 * np.vstack([np.zeros(4), np.eye(4)])})
        best = min(best, res.fun)
        if best < 0: break
    if best >= 0: badf += 1
print(json.dumps({'chords': nc, 'NROT': nr, 'E_central': round(nb0 / nr, 3), 'P_bad_central': round(bad0 / nr, 3), 'P_bad_free_upper': round(badf / nr, 3)}))
