"""rotopt.py — minimise the KKM threshold tau(QU) over rotations Q (fixed frame = rotated regular simplex fan, apex chosen per K) at one
configuration (agent open5). NUMERICAL: tau from kkm_block.solve (multi-start SLSQP; a lower bound of the exact threshold), Nelder-Mead over
so(4) coordinates starting from the contact-aligned rotation. A final strong recheck (32 starts) at the best rotation.
Usage: rotopt.py CONF.json [MAXFEV] [NSTART] [SEED]"""
import numpy as np, sys, os, json, time
from scipy.optimize import minimize
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kkm_block import load, frame, solve
from geom5 import simplex_dirs
P, r = load(sys.argv[1]); maxfev = int(sys.argv[2]) if len(sys.argv) > 2 else 150
ns = int(sys.argv[3]) if len(sys.argv) > 3 else 8; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
U = simplex_dirs(); V0 = frame(P, 'al'); Q0 = np.linalg.lstsq(U, V0, rcond=None)[0]     # V0 = U Q0
iu = np.triu_indices(4, 1)
def rot(z):
    A = np.zeros((4, 4)); A[iu] = z; A = A - A.T; return Q0 @ expm(A)
cache = {}
def f(z):
    k = tuple(np.round(z, 6))
    if k in cache: return cache[k]
    tau, b, X = solve(P, r, U @ rot(z), np.random.default_rng(seed), ns, maxiter=300)
    cache[k] = tau; return tau
t0 = time.time(); best = (f(np.zeros(6)), np.zeros(6)); hist = [round(best[0], 5)]
rng = np.random.default_rng(seed + 100)
for trial in range(3):
    z0 = best[1] + (0 if trial == 0 else rng.normal(scale=0.15, size=6))
    res = minimize(f, z0, method='Nelder-Mead', options={'maxfev': maxfev, 'xatol': 1e-3, 'fatol': 1e-4,
                   'initial_simplex': z0 + 0.12 * np.vstack([np.zeros(6), np.eye(6)])})
    if res.fun < best[0]: best = (res.fun, res.x)
    hist.append(round(float(res.fun), 5))
tau_chk, b, X = solve(P, r, U @ rot(best[1]), np.random.default_rng(seed + 7), 32, maxiter=400)
print(json.dumps({'conf': sys.argv[1], 'r': round(r, 5), 'tau_aligned': hist[0], 'trials': hist[1:], 'best_search': round(best[0], 5),
                  'best_recheck32': round(tau_chk, 5), 'z': np.round(best[1], 4).tolist(), 'evals': len(cache), 'sec': round(time.time() - t0, 1)}), flush=True)
