"""rotsearch.py — is ANY fixed rotation (regular fan Q U, apex per K) unblocked at a configuration? Nelder-Mead over Q = expm(A(theta)) Q0
minimising the KKM blocking threshold tau(Q U, p) (multi-start SLSQP lower bound, common random numbers), then a 64-start recheck of the
best rotation. NUMERICAL. Usage: rotsearch.py CONF.json KIND SEED OUT.jsonl  (KIND: aligned | near:EPS | haar)"""
import sys, json, time, numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U
from rotblock import tau, sample_omega
C = json.load(open(sys.argv[1])); P = np.array(C['P']); r = C['r']; kind, seed, out = sys.argv[2], int(sys.argv[3]), sys.argv[4]
rng0 = np.random.default_rng(seed); Z = sample_omega(np.random.default_rng(7), P, r, 30000)
def skew(th):
    A = np.zeros((4, 4)); A[np.triu_indices(4, 1)] = th; return A - A.T
if kind == 'aligned': Q0 = np.eye(4)
elif kind.startswith('near:'):
    eps = float(kind[5:]); A = rng0.normal(size=(4, 4)); A = A - A.T; A /= np.linalg.norm(A); Q0 = expm(eps * A)
else:
    M = rng0.normal(size=(4, 4)); Q0, Rr = np.linalg.qr(M); Q0 = Q0 * np.sign(np.diag(Rr))
NS = 16; t0 = time.time(); f = open(out, 'a'); hist = []
def obj(th):
    Q = expm(skew(th)) @ Q0; t, _ = tau(P, U @ Q.T, r, np.random.default_rng(12345), NS, Z=Z)
    hist.append(t); return t
res = minimize(obj, np.zeros(6), method='Nelder-Mead', options={'maxfev': 160, 'initial_simplex': np.vstack([np.zeros(6), 0.06 * np.eye(6)]), 'xatol': 1e-3, 'fatol': 1e-5})
Qb = expm(skew(res.x)) @ Q0
tr, _ = tau(P, U @ Qb.T, r, np.random.default_rng(seed + 999), 64, Z=Z)
f.write(json.dumps({'conf': sys.argv[1], 'kind': kind, 'seed': seed, 'tau_start': round(hist[0], 6), 'tau_min_search': round(float(res.fun), 6),
                    'tau_recheck64': round(tr, 6), 'nfev': len(hist), 'sec': round(time.time() - t0, 1), 'Q': Qb.round(10).tolist()}) + '\n')
f.close()

