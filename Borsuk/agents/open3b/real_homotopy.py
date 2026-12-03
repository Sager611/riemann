r"""real_homotopy.py - homotopy realisation of relaxation-feasible residual candidates in the TRUE crux geometry (r = 1/3, W and Π
2-dimensional): solve with edge threshold T_k² rising from 0.90 to 0.998001 (warm starts), maximising the slack at each stage; several
initialisations (abstract b-angles, |b| in [0.3, 0.5], u inside the cell).  Reports the slack reached at T = 0.999 for every candidate.
Usage: real_homotopy.py JSON NSTART SEED"""
import sys, json, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
J = json.load(open(sys.argv[1])); NST, SEED = int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; Pc = P[:, :2]; B2 = 1 / 16
def run(c):
    pts = c['points']; E = set(tuple(e) for e in c['edges']); n = len(pts); cells = [p[1] for p in pts]
    def mk(T2):
        def cons(v):
            X = v[:-1].reshape(n, 4); t = v[-1]; out = []
            for a in range(n):
                x = X[a]; out += [R * R - x @ x - t] + list(1 - ((x[None] - P) ** 2).sum(1) - t) + [x[2:] @ x[2:] - B2 - t]
                d = ((x[:2][None] - Pc) ** 2).sum(1); k = cells[a]; out += [d[j] - d[k] - t for j in range(3) if j != k]
            for a, b in itertools.combinations(range(n), 2):
                dd = ((X[a] - X[b]) ** 2).sum(); out.append(1 - dd - t)
                if (a, b) in E: out.append(dd - T2 - t)
            return np.array(out)
        return cons
    best = -9
    for s in range(NST):
        X0 = []
        for ph, k in pts:
            a = np.radians(ph + rng.normal(scale=6)); rb = rng.uniform(0.3, 0.5)
            X0.append(np.r_[Pc[k] * rng.uniform(0.1, 0.7), rb * np.cos(a), rb * np.sin(a)])
        v = np.r_[np.concatenate(X0), -0.1]
        for T2 in (0.90, 0.94, 0.97, 0.985, 0.993, 0.998001):
            cons = mk(T2)
            r = minimize(lambda w: -w[-1], v, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 1500, 'ftol': 1e-12})
            v = r.x
        cons = mk(0.998001)
        if cons(v).min() > -1e-8: best = max(best, v[-1])
        if best > 0: return best, v
    return best, None
for k, c in enumerate(J):
    if c['t'] is None or c['t'] < -1e-6: continue
    b, v = run(c)
    print(f'{k}: {len(c["points"])} pts, {len(c["edges"])} edges: best slack at T = 0.999: {b:.5f}' + ('  REALISED' if b > 0 else ''), flush=True)
    if b > 0: np.save(f'Borsuk/agents/open3b/out/homotopy_real_{k}.npy', np.vstack([P, v[:-1].reshape(len(c['points']), 4)]))
