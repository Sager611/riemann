r"""dim_core.py - minimal sub-configuration of a relaxation-feasible residual candidate that is still NOT realisable in the true
2 + 2-dimensional geometry (point deletion; realisability by SLSQP multistart incl. SDP-projected starts).  Usage: dim_core.py JSON INDEX NST SEED"""
import sys, json, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
J = json.load(open(sys.argv[1])); c = J[int(sys.argv[2])]; NST, SEED = int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; Pc = P[:, :2]; T2 = 0.998001; B2 = 1 / 16
def realise(pts, E):
    n = len(pts); cells = [p[1] for p in pts]; Es = set(E)
    def cons(v):
        X = v[:-1].reshape(n, 4); t = v[-1]; out = []
        for a in range(n):
            x = X[a]; out += [R * R - x @ x - t] + list(1 - ((x[None] - P) ** 2).sum(1) - t) + [x[2:] @ x[2:] - B2 - t]
            d = ((x[:2][None] - Pc) ** 2).sum(1); k = cells[a]; out += [d[j] - d[k] - t for j in range(3) if j != k]
        for a, b in itertools.combinations(range(n), 2):
            dd = ((X[a] - X[b]) ** 2).sum(); out.append(1 - dd - t)
            if (a, b) in Es: out.append(dd - T2 - t)
        return np.array(out)
    best = -9
    for s in range(NST):
        X0 = []
        for ph, k in pts:
            a = np.radians(ph + rng.normal(scale=10)); rb = rng.uniform(0.3, 0.55)
            X0.append(np.r_[Pc[k] * rng.uniform(0.05, 0.6), rb * np.cos(a), rb * np.sin(a)])
        r = minimize(lambda v: -v[-1], np.r_[np.concatenate(X0), -0.1], constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-12})
        if cons(r.x).min() > -1e-8: best = max(best, r.x[-1])
        if best > 0: break
    return best
pts = [tuple(p) for p in c['points']]; E = [tuple(e) for e in c['edges']]
def sub(keep):
    idx = {v: k for k, v in enumerate(keep)}
    return [pts[v] for v in keep], [(idx[i], idx[j]) for i, j in E if i in idx and j in idx]
cur = list(range(len(pts))); s0 = realise(*sub(cur)); print(f'start {len(cur)} points, best slack {s0:.5f}', flush=True)
for v in list(cur):
    trial = [w for w in cur if w != v]
    s = realise(*sub(trial))
    if s < 0: cur = trial; print(f'  drop {v}: still unrealised ({s:.5f}), {len(cur)} left', flush=True)
print('MINIMAL 2+2-UNREALISED CORE:', len(cur), 'points', sub(cur), flush=True)
