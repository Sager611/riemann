"""sdpbar.py (agent geo5): SDP barrier for dimension-free proofs of Lemma SEP.
For a constraint system (H, F) (default: the 5-point parity path P5 of enum/real_m5_k5.jsonl idx 15) find a Gram matrix (any rank)
with five contacts (|p|^2 = r, sum lam p = 0, pairwise in [1/2, 1]), points strictly inside the ball, all distances <= 1 and every
edge / far relation >= T, then turn it into an EXACT rational realisation in R^d (d = rank): contacts rho * u_a (u_a rational unit
vectors in R^4 x 0, rho rational), points rational.  Writes certs/sdpbar_<name>.json; verify with sdpbar_verify.py.
Usage: sdpbar.py IDX NAME [T_NUM T_DEN] [MU]"""
import sys, json
import numpy as np
from fractions import Fraction as Fr
import cvxpy as cp
from scipy.optimize import minimize
sys.path.insert(0, '.')

IDX = int(sys.argv[1]); NAME = sys.argv[2]
TN, TD = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (99, 100)
MU = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-4
T = TN / TD; T2 = T * T
R = [json.loads(l) for l in open('enum/real_m5_k5.jsonl')]
rec = [x for x in R if x['idx'] == IDX][0]
k = rec['k']; n = 5 + k


def sdp(lam, r, mu, want_G=False):
    G = cp.Variable((n, n), symmetric=True); t = cp.Variable()
    d2 = lambda u, w: G[u, u] + G[w, w] - 2 * G[u, w]
    cons = [G >> 0] + [G[a, a] == r for a in range(5)] + [G[v, v] <= r - mu for v in range(5, n)]
    cons.append(np.asarray(lam) @ G[0:5, :] == 0)
    for u in range(n):
        for w in range(u + 1, n): cons.append(d2(u, w) <= 1 - mu)
    for a in range(5):
        for b in range(a + 1, 5): cons.append(d2(a, b) >= 0.25 + mu)
    for i, j in rec['edges']: cons.append(d2(5 + i, 5 + j) >= T2 + t)
    for i in range(k):
        for a in rec['F'][i]: cons.append(d2(5 + i, a) >= T2 + t)
    cons.append(t <= 0.05)
    prob = cp.Problem(cp.Maximize(t), cons)
    try: prob.solve(solver='CLARABEL')
    except cp.error.SolverError: return -1, None
    if t.value is None: return -1, None
    return float(t.value), G.value


import os
RFIX = float(os.environ['SB_R']) if 'SB_R' in os.environ else None
lam0 = np.array([float(x) for x in os.environ.get('SB_LAM', '0.199,0.123,0.157,0.261,0.26').split(',')])
if RFIX is None:
    def f(p):
        lam = np.abs(p[:5]); lam = lam / lam.sum(); r = 0.3 + 0.075 / (1 + np.exp(-p[5]))
        return -sdp(lam, r, MU)[0]
    r0 = 0.3696
    best = minimize(f, np.r_[lam0, np.log((r0 - 0.3) / (0.375 - r0))], method='Nelder-Mead', options={'maxiter': 400, 'xatol': 1e-5, 'fatol': 1e-7})
    p = best.x; lam = np.abs(p[:5]); lam /= lam.sum(); r = 0.3 + 0.075 / (1 + np.exp(-p[5]))
else:
    def f(p):
        lam = np.exp(p); lam = lam / lam.sum(); return -sdp(lam, RFIX, MU)[0]
    best = minimize(f, np.log(lam0), method='Nelder-Mead', options={'maxiter': 300, 'xatol': 1e-6, 'fatol': 1e-8})
    lam = np.exp(best.x); lam /= lam.sum(); r = RFIX
tbest, G = sdp(lam, r, MU)
print('SDP max t (margins mu=%g): %.6f at lam %s r %.6f' % (MU, tbest, np.round(lam, 4), r), flush=True)
assert tbest > 0, 'no SDP-feasible point'
# embedding
w, V = np.linalg.eigh(G); keep = w > 1e-5 * w.max(); X = V[:, keep] * np.sqrt(w[keep]); d = int(keep.sum())
print('rank', d, 'eigenvalues', np.round(w[keep], 6))
# rotate so that the contacts span the first 4 coordinates
Qc, _ = np.linalg.qr(X[:5].T)          # d x 5, but contacts span 4 dims: use SVD instead
U, S, Wt = np.linalg.svd(X[:5], full_matrices=True)
basis = Wt                              # rows: right singular vectors; first 4 span contact space
Y = X @ basis.T                         # coordinates; contacts now (approximately) zero beyond 4
print('contact residual beyond 4 dims', np.abs(Y[:5, 4:]).max())


def rat_unit(v, den=2 ** 24):
    """rational unit vector near v (|v| = 1) by inverse stereographic projection from -e_last"""
    v = v / np.linalg.norm(v); m = len(v)
    if v[-1] < -0.9: v = -v; flip = True
    else: flip = False
    s = [Fr(int(round(v[i] / (1 + v[-1]) * den)), den) for i in range(m - 1)]
    q = sum(x * x for x in s)
    u = [2 * x / (1 + q) for x in s] + [(1 - q) / (1 + q)]
    return [-x for x in u] if flip else u


rho = Fr(int(round(np.sqrt(r) * 2 ** 30)), 2 ** 30)
C = [[rho * x for x in rat_unit(Y[a, :4])] + [Fr(0)] * (d - 4) for a in range(5)]
P = [[Fr(int(round(Y[i, j] * 2 ** 40)), 2 ** 40) for j in range(d)] for i in range(5, n)]
out = {'name': NAME, 'source': 'enum/real_m5_k5.jsonl idx %d' % IDX, 'T': '%d/%d' % (TN, TD), 'dim': d, 'r': str(rho * rho),
       'edges': rec['edges'], 'F': rec['F'], 'contacts': [[str(x) for x in c] for c in C], 'points': [[str(x) for x in p] for p in P]}
json.dump(out, open('certs/sdpbar_%s.json' % NAME, 'w'), indent=0)
print('written certs/sdpbar_%s.json' % NAME)

