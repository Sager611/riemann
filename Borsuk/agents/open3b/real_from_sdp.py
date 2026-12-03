r"""real_from_sdp.py - realise a relaxation-feasible abstract patch graph in true geometry (rank 2 + 2) starting from the SDP solution:
solve the rank-relaxed SDP (as sdp_cegar.py), project the W-Gram (with contacts) and the Pi-Gram to rank 2, align the W-part to the true
contacts (Procrustes), then SLSQP on all constraints (cells, |b| > 1/4, edges >= T, pairs <= 1, Omega_3) maximising the slack;
multistart with random rotations of the Pi-part and perturbations.  Usage: real_from_sdp.py JSON INDEX NSTART SEED"""
import sys, json, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, cvxpy as cp
from scipy.optimize import minimize
import c3b
J = json.load(open(sys.argv[1])); c = J[int(sys.argv[2])]; NST, SEED = int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
cells = [p[1] for p in c['points']]; E = set(tuple(e) for e in c['edges']); n = len(cells); T2 = 0.998001; B2 = 1 / 16
R = 1 / np.sqrt(3); P = c3b.P[:3]; Pc = P[:, :2]
m = 3 + n; GW = cp.Variable((m, m), PSD=True); GB = cp.Variable((n, n), PSD=True); t = cp.Variable()
cons = [GW[:3, :3] == Pc @ Pc.T]
du2 = lambda i, j: GW[3 + i, 3 + i] + GW[3 + j, 3 + j] - 2 * GW[3 + i, 3 + j]
dup = lambda i, k: GW[3 + i, 3 + i] + GW[k, k] - 2 * GW[3 + i, k]
db2 = lambda i, j: GB[i, i] + GB[j, j] - 2 * GB[i, j]
for i in range(n):
    cons += [GW[3 + i, 3 + i] + GB[i, i] <= 1 / 3, GB[i, i] >= B2] + [dup(i, k) + GB[i, i] <= 1 for k in range(3)]
    cons += [dup(i, cells[i]) <= dup(i, k) for k in range(3) if k != cells[i]]
for i, j in itertools.combinations(range(n), 2):
    dd = du2(i, j) + db2(i, j); cons.append(dd <= 1 - t)
    if (i, j) in E: cons.append(dd >= T2 + t)
cp.Problem(cp.Maximize(t), cons).solve(solver=cp.CLARABEL)
print('SDP slack', float(t.value), 'eig W', np.round(np.linalg.eigvalsh(GW.value)[::-1][:4], 3), 'eig Pi', np.round(np.linalg.eigvalsh(GB.value)[::-1][:4], 3), flush=True)
def rank2(G):
    w, V = np.linalg.eigh(G); idx = np.argsort(w)[::-1][:2]; return V[:, idx] * np.sqrt(np.maximum(w[idx], 0))
Wc = rank2(GW.value); U_, _, Vt = np.linalg.svd(Wc[:3].T @ Pc); Rot = U_ @ Vt; Wc = Wc @ Rot         # align contacts
Bc = rank2(GB.value)
def consf(v):
    X = v[:-1].reshape(n, 4); tt = v[-1]; out = []
    for a in range(n):
        x = X[a]; out += [R * R - x @ x - tt] + list(1 - ((x[None] - P) ** 2).sum(1) - tt) + [x[2:] @ x[2:] - B2 - tt]
        d = ((x[:2][None] - Pc) ** 2).sum(1); k = cells[a]; out += [d[j] - d[k] - tt for j in range(3) if j != k]
    for a, b in itertools.combinations(range(n), 2):
        dd = ((X[a] - X[b]) ** 2).sum(); out.append(1 - dd - tt)
        if (a, b) in E: out.append(dd - T2 - tt)
    return np.array(out)
best = (-9, None)
for s in range(NST):
    th = rng.uniform(0, 2 * np.pi); Rb = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    X0 = np.c_[Wc[3:], Bc @ Rb] + rng.normal(scale=0.02 * (s > 0), size=(n, 4))
    r = minimize(lambda v: -v[-1], np.r_[X0.ravel(), -0.05], constraints=[{'type': 'ineq', 'fun': consf}], method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-12})
    cv = consf(r.x).min(); val = r.x[-1] if cv > -1e-8 else -9
    if val > best[0]: best = (val, r.x)
    print(f'start {s}: slack {val:.5f}', flush=True)
print(f'BEST true-geometry slack {best[0]:.5f} ->', 'REALISED' if best[0] > 0 else 'not realised', flush=True)
if best[0] > 0: np.save(f'Borsuk/agents/open3b/out/realsdp_{sys.argv[2]}.npy', np.vstack([P, best[1][:-1].reshape(n, 4)]))
