"""fan_struct.py - structure of best fans (open3b)."""
import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(0)
E = np.eye(5) - 0.2; U, S, Vt = np.linalg.svd(E); V5 = U[:, :4] * S[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def worst(X, D, p):
    cl = np.argmax((X - p[6:10]) @ (V5 @ mat(p).T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
files = sys.argv[1:]
for f in files:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f); D = np.sqrt(c3b.dist2(X))
    res_all = []
    for rep in range(4):
        best = (9, None)
        for it in range(1500):
            pr = np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.15]
            w = worst(X, D, pr)
            if w < best[0]: best = (w, pr)
        res = minimize(lambda p: worst(X, D, p), best[1], method='Nelder-Mead', options={'maxiter': 4000})
        res_all.append((res.fun, res.x))
    res_all.sort(key=lambda t: t[0])
    for val, p in res_all[:2]:
        Q = mat(p); dirs = V5 @ Q.T; c = p[6:10]
        cl = np.argmax((X - c) @ dirs.T, 1)
        print(f'{f.split("/")[-1]}: fan worst {val:.4f}, apex W {np.round(c[:2],3)} Pi {np.round(c[2:],3)}')
        for i in range(5):
            dW = dirs[i, :2]; dP = dirs[i, 2:]
            angW = np.degrees(np.arctan2(dW[1], dW[0])); angP = np.degrees(np.arctan2(dP[1], dP[0]))
            cont = [k for k in range(3) if cl[k] == i]
            print(f'   v{i}: |W| {np.linalg.norm(dW):.3f} angW {angW:7.1f}  |Pi| {np.linalg.norm(dP):.3f} angPi {angP:7.1f}  contacts {cont}  n {np.sum(cl == i)}')

