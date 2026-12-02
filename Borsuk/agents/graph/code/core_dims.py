import sys, json, numpy as np
from scipy.optimize import minimize
d, SEP, ST, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
W = [int(v) for v in sys.argv[5].split(',')]
P_POS = int(sys.argv[6]) if len(sys.argv) > 6 else 0       # if > 0: also require pos(J-D) <= P_POS
rng = np.random.default_rng(seed)
N0 = 19; S = {1, 2, 3, 5, 7}; S |= {N0 - s for s in S}
n = len(W); A = np.array([[1.0 if ((W[j] - W[i]) % N0) in S else 0.0 for j in range(n)] for i in range(n)])
def f(z):
    X = z.reshape(n, d); G = X @ X.T; sq = np.diag(G); D = sq[:, None] + sq[None, :] - 2 * G
    R = D - 1; Rp = np.where(A > 0, R, np.maximum(R, 0)); np.fill_diagonal(Rp, 0)
    Q = np.maximum(SEP * SEP - D, 0); np.fill_diagonal(Q, 0)
    val = (Rp ** 2).sum() / 2 + (Q ** 2).sum() / 2
    gD = Rp - Q
    if P_POS:
        M = 1 - D; w, V = np.linalg.eigh(M)
        exc = np.maximum(w[::-1][P_POS:], 0); Vp = V[:, ::-1][:, P_POS:]
        val += (exc ** 2).sum(); gD = gD - (Vp * (2 * exc)) @ Vp.T
    g = 2 * (np.diag(gD.sum(1)) - gD) @ X * 2
    return val, g.ravel()
best = np.inf
for t in range(ST):
    res = minimize(f, rng.normal(size=n * d) * rng.uniform(0.2, 0.5), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-15, 'ftol': 1e-17})
    best = min(best, res.fun)
print(json.dumps({'d': d, 'sep': SEP, 'pos_cap': P_POS, 'min_obj': best}))
