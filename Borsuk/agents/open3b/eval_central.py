"""eval_central.py - best central simplex fan of a set: NROT fresh Haar rotations (P_good at T, min worst-cell diameter) +
Nelder-Mead (6 skew params, Q expm(A)) from the best NLOC.  (open3b)  Usage: eval_central.py NROT NLOC T files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(12345)
NROT, NLOC, T = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def skew(p):
    A = np.zeros((4, 4)); A[iu] = p; return A - A.T
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
for f in sys.argv[4:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    X = X[:, :4]; D = np.sqrt(c3b.dist2(X)); far = D >= 0.8
    I, J = np.nonzero(np.triu(far, 1)); dIJ = D[I, J].astype(np.float32); del D, far
    def worst_many(Qs):
        C = np.argmax(np.einsum('pd,nkd->npk', X, np.einsum('kd,ned->nke', V5, Qs)), 2)
        out = np.zeros(len(Qs), np.float32)
        for s0 in range(0, len(I), 20000):
            sl = slice(s0, s0 + 20000)
            out = np.maximum(out, np.where(C[:, I[sl]] == C[:, J[sl]], dIJ[None, sl], np.float32(0)).max(1))
        return out
    vals = []; Qall = []
    for s in range(0, NROT, 200):
        Qs = haar(min(200, NROT - s)); vals.append(worst_many(Qs)); Qall.append(Qs)
    vals = np.concatenate(vals); Qall = np.concatenate(Qall)
    pg = float(np.mean(vals < T)); order = np.argsort(vals)
    best = vals[order[0]]
    for k in order[:NLOC]:
        Q0 = Qall[k]
        fun = lambda p: float(worst_many((Q0 @ expm(skew(p)))[None])[0])
        r = minimize(fun, np.zeros(6), method='Nelder-Mead', options={'maxiter': 1500, 'initial_simplex': np.vstack([np.zeros(6), 0.05 * np.eye(6)])})
        best = min(best, r.fun)
    print(f.split('/')[-1], 'n', len(X), f'P_good(T={T}) {pg:.4f}', 'best random', round(float(vals[order[0]]), 4), 'best after NM', round(float(best), 4), flush=True)


