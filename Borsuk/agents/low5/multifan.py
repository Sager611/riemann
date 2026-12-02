"""multifan.py — can one admissible K block m fixed central simplex fans at once? (agent low5; multi-fan rule test, NUMERICAL)
Fans: the m best local optima found by random restarts + Nelder-Mead (diverse). Attacker: maximise tau subject to: for every fan k
a pair x_k, y_k in one closed cone i_k of fan k, in Omega5, |x_k - y_k|^2 >= tau^2, and all cross distances between different pairs
<= 1 (the union must be a set of diameter <= 1). Enumerates the cone choices (i_1..i_m), SLSQP from the fans' far pairs.
max tau < 1  =>  no admissible K blocks all m fans (with unit pairs): "use whichever fan splits K" works at this configuration.
Usage: multifan.py CONF.json m [nfans_pool] [seed]"""
import numpy as np, sys, json, itertools, time
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells, rand_rot
from fd import cells_diam2
from scipy.optimize import minimize
from scipy.linalg import expm
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; m = int(sys.argv[2])
NPOOL = int(sys.argv[3]) if len(sys.argv) > 3 else 6; rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
U5 = simplex_dirs(); t0 = time.time()
def skew(z):
    S = np.zeros((4, 4)); iu = np.triu_indices(4, 1); S[iu] = z; return S - S.T
def fanval(Q, a, ns=4, it=14):
    w, xp, xm = cells_diam2(P, r, fan_cells(U5 @ Q.T, a), None, nstart=ns, iters=it, seed=3); return float(np.where(w < 0, 0, w).max())
# diverse pool of good fans
cands = []
for _ in range(1500):
    Q = rand_rot(rng)
    if rng.uniform() < 0.5: Q[:, 0] = -Q[:, 0]
    cands.append((fanval(Q, np.zeros(4)), Q))
cands.sort(key=lambda t: t[0]); pool = []
for v0, Q0 in cands[:40]:
    if len(pool) >= NPOOL: break
    if any(np.linalg.norm(Q0 - Qp) < 0.5 for _, Qp, _ in pool): continue
    f = lambda z: fanval(expm(skew(z[:6])) @ Q0, z[6:])
    res = minimize(f, np.zeros(10), method='Nelder-Mead', options={'maxfev': 500, 'initial_simplex': np.vstack([np.zeros(10), 0.04 * np.eye(10)])})
    pool.append((res.fun, expm(skew(res.x[:6])) @ Q0, res.x[6:]))
pool.sort(key=lambda t: t[0])
print(json.dumps({'pool_values': [round(p[0], 4) for p in pool], 'sec': round(time.time() - t0)}), flush=True)
def cone_cons(x, V, a, i):
    return np.array([(x - a) @ (V[i] - V[j]) for j in range(5) if j != i])
best_overall = (0, None)
for combo in itertools.combinations(range(len(pool)), m):
    fans = [pool[k] for k in combo]; Vs = [U5 @ f[1].T for f in fans]; As = [f[2] for f in fans]
    # starting far pairs per cone
    fp = []
    for V, a in zip(Vs, As):
        w, xp, xm = cells_diam2(P, r, fan_cells(V, a), None, nstart=8, iters=20, seed=5); fp.append((w, xp, xm))
    best = (0, None)
    for cones in itertools.product(range(5), repeat=m):
        if any(fp[k][0][cones[k]] < 0.95 for k in range(m)): continue      # cone without a near-far pair cannot block
        z0 = np.concatenate([np.r_[fp[k][1][cones[k]], fp[k][2][cones[k]]] for k in range(m)] + [[0.95]])
        def cons(z):
            X = z[:8 * m].reshape(m, 2, 4); tau = z[-1]; out = []
            for k in range(m):
                for p in X[k]: out += [r - p @ p] + list(1 - ((p - P) ** 2).sum(1)) + list(cone_cons(p, Vs[k], As[k], cones[k]))
                out.append(((X[k][0] - X[k][1]) ** 2).sum() - tau * tau)
            for k in range(m):
                for l in range(k + 1, m):
                    for p in X[k]:
                        for q in X[l]: out.append(1 - ((p - q) ** 2).sum())
            return np.array(out)
        res = minimize(lambda z: -z[-1], z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 400, 'ftol': 1e-12})
        if cons(res.x).min() > -1e-9 and res.x[-1] > best[0]: best = (res.x[-1], cones)
    print(json.dumps({'fans': list(combo), 'fan_values': [round(f[0], 4) for f in fans], 'max_tau': round(float(best[0]), 5), 'cones': best[1], 'sec': round(time.time() - t0)}), flush=True)
    if best[0] > best_overall[0]: best_overall = best
