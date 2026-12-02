"""bestfan_set.py — best central simplex fan (rotation + apex) on a FINITE set: min over fans of the max same-cell distance
(agent low5; NUMERICAL; fan_cegar5's defender with 30,000 random fans + Nelder-Mead on the best 40). Usage: bestfan_set.py X.npy [seed]"""
import sys, json, numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
X = np.load(sys.argv[1])[:, :4]; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu = np.triu_indices(4, 1); FL = np.diag([1.0, 1, 1, -1])
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; Q = expm(A); return Q @ FL if p[10] > 0 else Q
G = X @ X.T; nx = np.diag(G); D = np.sqrt(np.maximum(nx[:, None] + nx[None] - 2 * G, 0))
I, J = np.nonzero(np.triu(D >= 0.6, 1)); DP = D[I, J]
def val(p):
    cl = np.argmax((X - p[6:10]) @ (V5 @ mat(p).T).T, 1); same = cl[I] == cl[J]
    return float(DP[same].max()) if same.any() else 0.0
cand = []
for _ in range(30000):
    p = np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.05, float(rng.uniform() < 0.5)]; cand.append((val(p), p))
cand.sort(key=lambda t: t[0]); best = cand[0]
for v0, p0 in cand[:40]:
    f = lambda z: val(np.r_[z, p0[10]])
    res = minimize(f, p0[:10], method='Nelder-Mead', options={'maxiter': 2500, 'xatol': 1e-6, 'fatol': 1e-7})
    if res.fun < best[0]: best = (res.fun, np.r_[res.x, p0[10]])
print(json.dumps({'set': sys.argv[1].split('/')[-1], 'n': len(X), 'best_fan_random': round(cand[0][0], 5), 'best_fan': round(best[0], 5)}))
