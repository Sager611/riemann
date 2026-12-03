r"""d3_adv.py - can far points make all three contact shadows dense?  (robust D3 for far points, PATCH.md §4)
Find K points per contact v (18 total for K = 6) with y in Omega_3, |y - p_v| >= T, |b(y)| >= beta, all pairwise distances <= 1 (and to
the contacts), and b-directions within +-W deg of targets spaced 360/K apart (rotated per contact by a free offset) -> every shadow
has all gaps <= 360/K + 2W < 90 deg (D3 fails).  SLSQP multistart, maximising the minimum slack (NUMERICAL).
Usage: d3_adv.py T beta K W NSTART SEED"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, BETA, K, W, NST, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; N = 3 * K
tgt = np.radians(np.arange(K) * 360 / K); Wr = np.radians(W)
iu = np.triu_indices(N, 1)
def unpack(z): return z[:4 * N].reshape(N, 4), z[4 * N:4 * N + 3], z[-1]
def cons(z):
    Y, off, t = unpack(z); out = []
    out.append(R * R - np.sum(Y * Y, 1) - t)                                   # in ball
    out.append((1 - ((Y[:, None] - P[None]) ** 2).sum(-1)).ravel() - t)       # within 1 of contacts
    own = np.repeat(np.arange(3), K)
    out.append(((Y - P[own]) ** 2).sum(1) - T * T - t)                       # T-far from own contact
    out.append(np.sum(Y[:, 2:] ** 2, 1) - BETA ** 2 - t)                     # far
    D2 = ((Y[:, None] - Y[None]) ** 2).sum(-1); out.append(1 - D2[iu] - t)   # diameter
    ang = np.arctan2(Y[:, 3], Y[:, 2]); tg = np.tile(tgt, 3) + off[own]
    out.append(np.cos(ang - tg) - np.cos(Wr) - t)                            # direction within W of target
    return np.concatenate(out)
best = (-9, None)
for s in range(NST):
    off = rng.uniform(0, 2 * np.pi, 3); Y0 = []
    for v in range(3):
        for k in range(K):
            a = tgt[k] + off[v]; bvec = 0.35 * np.r_[np.cos(a), np.sin(a)]
            wv = -P[v][:2] / np.linalg.norm(P[v][:2]) * 0.25 + rng.normal(scale=0.05, size=2)
            Y0.append(np.r_[wv, bvec])
    z0 = np.r_[np.array(Y0).ravel(), off, -0.5]
    r = minimize(lambda z: -z[-1], z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 3000, 'ftol': 1e-12})
    c = cons(r.x); val = min(c.min() + r.x[-1], 0) if False else c.min() + r.x[-1]
    t = r.x[-1]
    if t > best[0]: best = (t, r.x)
    print(f'start {s}: slack t = {t:.5f} (success {r.success})', flush=True)
Y, off, t = unpack(best[1])
print(f'BEST slack {t:.5f}: {"FEASIBLE - all three far shadows dense (D3 fails)" if t >= 0 else "infeasible in this search"}')
np.save(f'Borsuk/agents/open3b/out/d3adv_T{T}_b{BETA}_K{K}_s{SEED}.npy', np.vstack([P, Y]))
