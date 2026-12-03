r"""real_graph.py - true-geometry realisation (r = 1/3, rank 2 + 2) of an abstract patch graph: points with prescribed closed cells,
|b| > 1/4, every listed edge at distance >= T, all pairs <= 1, in Omega_3.  Optionally (DEL=1) each point also gets two exterior
deleters (|b| <= 1/4, closed cells of the two other contacts, at distance >= T from it, all pairs <= 1).  SLSQP multistart.
Usage: real_graph.py JSON INDEX NSTART SEED"""
import sys, json, itertools, os; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
J = json.load(open(sys.argv[1])); cand = [c for c in J if c['t'] is not None and c['t'] >= -1e-6][int(sys.argv[2])]
NST, SEED = int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED); DEL = os.environ.get('DEL') == '1'
pts = cand['points']; E = set(tuple(e) for e in cand['edges']); n = len(pts); cells = [p[1] for p in pts]
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16
dels = [(i, k) for i in range(n) for k in range(3) if k != cells[i]] if DEL else []
N = n + len(dels)
def cons(v):
    X = v[:-1].reshape(N, 4); t = v[-1]; out = []
    for a in range(N):
        x = X[a]; out += [R * R - x @ x - t] + list(1 - ((x[None] - P) ** 2).sum(1) - t)
        c = cells[a] if a < n else dels[a - n][1]
        d = ((x[:2][None] - P[:, :2]) ** 2).sum(1); out += [d[j] - d[c] - t for j in range(3) if j != c]
        out.append((x[2:] @ x[2:] - B2 - t) if a < n else (B2 - x[2:] @ x[2:] - t))
    for a, b in itertools.combinations(range(N), 2):
        dd = ((X[a] - X[b]) ** 2).sum(); out.append(1 - dd - t)
        if (a < n and b < n and ((a, b) in E or (b, a) in E)): out.append(dd - T2 - t)
    for q, (i, k) in enumerate(dels): out.append(((X[n + q] - X[i]) ** 2).sum() - T2 - t)
    return np.array(out)
best = (-9, None)
for s in range(NST):
    X0 = []
    for i, (ph, k) in enumerate(pts):
        a = np.radians(ph + rng.normal(scale=8)); rb = rng.uniform(0.3, 0.55)
        X0.append(np.r_[P[k][:2] * rng.uniform(0.05, 0.6), rb * np.cos(a), rb * np.sin(a)])
    for (i, k) in dels:
        X0.append(np.r_[P[k][:2] * rng.uniform(0.3, 0.9), -X0[i][2:] * 0.4])
    r = minimize(lambda v: -v[-1], np.r_[np.concatenate(X0), -0.1], constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-12})
    c = cons(r.x).min(); val = r.x[-1] if c > -1e-8 else -9
    if val > best[0]: best = (val, r.x)
    print(f'start {s}: slack {val:.5f}', flush=True)
print(f'candidate {sys.argv[2]} ({n} points, {len(E)} edges, deleters {len(dels)}): BEST slack {best[0]:.5f} ->', 'REALISED' if best[0] > 0 else 'not realised', flush=True)
if best[0] > 0: np.save(f'Borsuk/agents/open3b/out/realgraph_{os.path.basename(sys.argv[1])}_{sys.argv[2]}_del{int(DEL)}.npy', np.vstack([P, best[1][:-1].reshape(N, 4)]))
