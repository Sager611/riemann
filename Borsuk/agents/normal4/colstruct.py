# colstruct.py SET.npy MARGIN_DEG [NQ] : structure of an optimal adapted normal colouring (SINGULAR.md s7):
# colour the eps-conflict graph (pessimistic cells, SLSQP angles from xang OUT_ang.npy) at eps = margin - 0.5, then fit a rotated
# simplex fan in NORMAL space: agreement of colour(y) with argmax_j <c_y, Q w_j> (c_y = LDP point of L_X(y)), best colour permutation.
import numpy as np, sys, json, itertools
from scipy.optimize import linear_sum_assignment, nnls, minimize
from scipy.linalg import expm
from pysat.solvers import Cadical153
import xconf_lib as xl
r = 1/3; X = np.load(sys.argv[1]); n = len(X); eps = float(sys.argv[2]) - 0.5; NQ = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
A = np.load(sys.argv[1].replace('.npy', '_ang.npy')) if len(sys.argv) < 5 else np.load(sys.argv[4])
rows = [xl.rows_minus(X, X[i], r) for i in range(n)]
def ldp_pt(Am, b):
    E = np.vstack([Am.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=50 * E.shape[1]); rr = E @ lam - f
    if np.linalg.norm(rr) < 1e-13 or abs(rr[4]) < 1e-15: return None
    u = -rr[:4] / rr[4]; return u / np.linalg.norm(u) if np.linalg.norm(u) <= 1 + 1e-9 else None
Cc = [ldp_pt(*rows[i]) for i in range(n)]; act = np.array([c is not None for c in Cc])
S = Cadical153()
for k in range(n):
    if act[k]: S.add_clause([int(5 * k + c + 1) for c in range(5)])
for i, j, a in A:
    if a < eps:
        for c in range(5): S.add_clause([int(-(5 * int(i) + c + 1)), int(-(5 * int(j) + c + 1))])
assert S.solve(); m = set(l for l in S.get_model() if l > 0)
col = np.array([next((c for c in range(5) if 5 * k + c + 1 in m), -1) for k in range(n)])
I = np.nonzero(act)[0]; Cm = np.array([Cc[i] for i in I]); cl = col[I]
E5 = np.eye(5) - 0.2; U_, S_, _ = np.linalg.svd(E5); W = U_[:, :4] * S_[:4]; W /= np.linalg.norm(W, axis=1, keepdims=True)
iu = np.triu_indices(4, 1); rng = np.random.default_rng(0)
def rot(p): Z = np.zeros((4, 4)); Z[iu] = p; return expm(Z - Z.T)
def agree(Q):
    lab = np.argmax(Cm @ (W @ Q.T).T, 1); M = np.zeros((5, 5))
    for a_, b_ in zip(cl, lab): M[a_, b_] += 1
    ri, ci = linear_sum_assignment(-M); return M[ri, ci].sum() / len(cl)
best = (0, None)
for _ in range(NQ):
    p = rng.normal(size=6) * 2; v = agree(rot(p))
    if v > best[0]: best = (v, p)
p = best[1]
for _ in range(3):
    o = minimize(lambda q: -agree(rot(q)), p, method='Nelder-Mead', options={'maxiter': 600}); p = o.x
print(json.dumps({'set': sys.argv[1], 'active': int(len(I)), 'eps': eps, 'best_random': round(best[0], 4), 'best_refined': round(agree(rot(p)), 4),
                  'colour_sizes': np.bincount(cl, minlength=5).tolist()}))
