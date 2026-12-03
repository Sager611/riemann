"""petfit2.py — mechanism test with a free apex (numerical): for rotations Q, max over apex c and the 27 Petersen structures (open5 Lemma PB)
of the strict-fit margin  min over structure points z = c + sqrt(0.3) Q m_v and contacts u of (1 - |z - p_u|^2, R - |z|^2).
A positive margin means the RIGID critical structure of the fan (frame QU, apex c) lies strictly inside Omega5.
Usage: petfit2.py CONF.json NROT SEED"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from petfit import structs, M, haar
from joint import U
C = json.load(open(sys.argv[1])); P = np.array(C['P']); R = C['r']; n, seed = int(sys.argv[2]), int(sys.argv[3]); rho = np.sqrt(0.3)
def best_fit(Q):
    A = rho * (M @ Q.T)                         # 10 x 4 structure offsets
    best = (-9, None, None)
    for j, s in enumerate(structs):
        B = A[s]
        def negm(y):
            c, t = y[:4], y[4]; return -t
        def cons(y):
            c, t = y[:4], y[4]; Z = B + c
            return np.r_[(1 - ((Z[:, None, :] - P[None]) ** 2).sum(2)).ravel() - t, R - (Z ** 2).sum(1) - t]
        y0 = np.r_[-B.mean(0) * 0.0, -1.0]
        res = minimize(negm, y0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 200, 'ftol': 1e-10})
        t = float(min(cons(res.x) + res.x[4]))
        if t > best[0]: best = (t, j, res.x[:4])
    return best
rng = np.random.default_rng(seed)
b0 = best_fit(np.eye(4)); print('aligned: margin %.4f structure %d |c| %.4f' % (b0[0], b0[1], np.linalg.norm(b0[2])), flush=True)
vals = []
for k in range(n):
    vals.append(best_fit(haar(rng))[0])
vals = np.array(vals)
print('Haar n=%d: fraction margin > 0: %.4f; min %.4f, 1%% %.4f, 10%% %.4f, median %.4f' % (n, (vals > 0).mean(), vals.min(), np.quantile(vals, 0.01), np.quantile(vals, 0.1), np.median(vals)))

