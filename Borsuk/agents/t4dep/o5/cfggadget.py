"""cfggadget.py (agent t4dep): JOINT configuration + gadget adversary against SEP-1c: contacts pairwise >= DMIN apart (so for DMIN >= 1/2
SEP-1c has five singleton clusters and equals SEP-1), r in [0.3015, 0.374], weights >= LMIN; k points in the 3-far type region
Omega_F (F = {0,1,2}, list {3,4}) forming a near-diametral ODD k-cycle (no 2-colouring from {3,4}), all pairs <= 1, strictly inside the ball.
Maximise the common slack t (SLSQP multistart).  If t > 0: EXACT construction — contacts rho * u_a with u_a exact rational unit vectors
(inverse stereographic projection) and rho rational (so |p_a|^2 = r = rho^2 exactly); gadget points rounded to 2^-36 — written to
o5/gadgets/ for the independent checker gadget_check.py.
Usage: cfggadget.py T_NUM T_DEN K DMIN LMIN NSTART SEED NAME"""
import sys, os, json
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
TN, TD, K = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); T = TN / TD
DMIN, LMIN, NST, SEED, NAME = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
F = [0, 1, 2]; rng = np.random.default_rng(SEED)
MODE = os.environ.get('CG_MODE', 'cycle')          # 'path': s - y_1 .. y_K - s' with s, s' of list {4} (far from 0..3), K even
if MODE == 'wheel':                                 # odd wheel: hub + K-cycle (K odd), all far from p0, p1 (lists within {2,3,4})
    F = [0, 1]; NP_ = K + 1; FARS = [F] * NP_; EDGES = [(i, (i + 1) % K) for i in range(K)] + [(K, i) for i in range(K)]
elif MODE == 'path':
    NP_ = K + 2; FARS = [[0, 1, 2, 3]] + [F] * K + [[0, 1, 2, 3]]; EDGES = [(i, i + 1) for i in range(NP_ - 1)]
else:
    NP_ = K; FARS = [F] * K; EDGES = [(i, (i + 1) % K) for i in range(K)]
def unpack(z): return z[:20].reshape(5, 4), z[20], z[21:21 + 4 * NP_].reshape(NP_, 4), z[-1]
def lam(P): return np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
def eq(z):
    P, r, X, t = unpack(z); return (P ** 2).sum(1) - r
def ineq(z):
    P, r, X, t = unpack(z); D2 = ((P[:, None] - P[None]) ** 2).sum(2); iu = np.triu_indices(5, 1)
    try: L = lam(P)
    except np.linalg.LinAlgError: L = -np.ones(5)
    XX = ((X[:, None] - X[None]) ** 2).sum(2); ju = np.triu_indices(NP_, 1)
    c = [D2[iu] - DMIN ** 2 - t, 0.9999 ** 2 - D2[iu] - t, L - LMIN - t, [r - 0.3015, 0.374 - r],
         r - (X ** 2).sum(1) - t, (1 - ((X[:, None] - P[None]) ** 2).sum(2)).ravel() - t,
         np.concatenate([((X[i] - P[FARS[i]]) ** 2).sum(1) for i in range(NP_)]) - T * T - t, 1 - XX[ju] - t,
         np.array([XX[i, j] for i, j in EDGES]) - T * T - t]
    return np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in c])
E = np.eye(5) - 0.2; U, S, _ = np.linalg.svd(E); V = U[:, :4] * S[:4]; V /= np.linalg.norm(V, axis=1, keepdims=True)
best = None
for st in range(NST):
    r0 = rng.uniform(0.33, 0.37); P0 = V + rng.normal(scale=0.25, size=(5, 4)); P0 = np.sqrt(r0) * P0 / np.linalg.norm(P0, axis=1, keepdims=True)
    u = -P0[F].mean(0); u /= np.linalg.norm(u); Q, _ = np.linalg.qr(np.c_[u, rng.normal(size=(4, 3))]); a1, a2 = Q[:, 1], Q[:, 2]
    th = np.pi * (NP_ - 1) / NP_ * np.arange(NP_); X0 = 0.25 * u + 0.48 * (np.cos(th)[:, None] * a1 + np.sin(th)[:, None] * a2)
    if MODE == 'wheel':
        th = np.pi * (K - 1) / K * np.arange(K); a3 = Q[:, 3]
        X0 = np.vstack([0.1 * u + 0.45 * (np.cos(th)[:, None] * a1 + np.sin(th)[:, None] * a2) - 0.25 * a3, 0.1 * u + 0.55 * a3])
    z0 = np.r_[P0.ravel(), r0, X0.ravel(), -0.3]
    try:
        res = minimize(lambda z: -z[-1], z0, method='SLSQP', constraints=[{'type': 'eq', 'fun': eq}, {'type': 'ineq', 'fun': ineq}], options={'maxiter': 1500, 'ftol': 1e-12})
    except Exception: continue
    if np.abs(eq(res.x)).max() < 1e-9 and ineq(res.x).min() > -1e-9 and (best is None or res.x[-1] > best[-1]): best = res.x
if best is None: print(json.dumps({'K': K, 'found': False})); sys.exit()
P, r, X, t = unpack(best)
out = {'T': '%d/%d' % (TN, TD), 'K': K, 'DMIN': DMIN, 'slack': float(t), 'r': float(r), 'weights': np.round(lam(P), 4).tolist(),
       'contact_dmin': float(np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)[np.triu_indices(5, 1)].min()))}
if t <= 1e-7: out['found'] = False; print(json.dumps(out)); sys.exit()
def rat_unit(d):
    k = int(np.argmax(d)); idx = [i for i in range(4) if i != k]
    tq = [Fr(int(round(d[i] / (1 + d[k]) * 2 ** 30)), 2 ** 30) for i in idx]; s = sum(x * x for x in tq); u = [None] * 4
    for j, i in enumerate(idx): u[i] = 2 * tq[j] / (1 + s)
    u[k] = (1 - s) / (1 + s); return u
rho = Fr(int(round(np.sqrt(r) * 2 ** 24)), 2 ** 24); Pex = [[rho * c for c in rat_unit(p / np.linalg.norm(p))] for p in P]
Gex = [[Fr(int(round(c * 2 ** 36)), 2 ** 36) for c in x] for x in X]
os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gadgets'), exist_ok=True)
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gadgets', NAME + '.json')
json.dump({'conf': 'cfggadget ' + NAME, 'r': str(rho * rho), 'T': '%d/%d' % (TN, TD), 'k': K, 'mode': MODE + {'path': ' s(4) - y(3,4)^K - s(4)', 'wheel': ' hub + odd K-cycle in Omega_{0,1}, lists within {2,3,4}'}.get(MODE, ' odd cycle in Omega_{0,1,2}, lists {3,4}'),
           'contacts': [[str(c) for c in p] for p in Pex], 'points': [[str(c) for c in g] for g in Gex]}, open(fn, 'w'), indent=1)
out['found'] = True; out['file'] = fn; print(json.dumps(out))
