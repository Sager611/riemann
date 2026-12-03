r"""r34_geom.py - falsify candidate admissibility lemmas for PLE(1/4, 0.999) at r = 1/3 (PATCH.md §10).
R4: a patch point x (|b| > 1/4) can lose a contact colour k (x at distance >= T from an exterior z of closed cell k, |b_z| <= 1/4,
    x outside the 1/20-thick cell k) only if |u_x| >= 0.38.  Search: minimise |u_x| (contacts, x, z pairwise <= 1, in Omega_3).
R3: two patch points x, y of the same cell, |x - y| >= T, each losing BOTH other contact colours (four exterior deleters z1..z4) do
    not coexist in an admissible set.  Search: maximise the common slack t (SLSQP multistart).
Usage: r34_geom.py NSTART SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16; TH = 1 / 20
def om(p, t): return np.r_[R * R - p @ p - t, 1 - ((p[None] - P) ** 2).sum(1) - t]
def dW(p): return ((p[:2][None] - P[:, :2]) ** 2).sum(1)
def incell(p, k, t, thick=0.0): d = dW(p); return np.array([d[j] - d[k] + thick - t for j in range(3) if j != k])
def outthick(p, k, t): d = dW(p); return np.array([d[k] - min(d[j] for j in range(3) if j != k) - TH - t])   # x not in the thick cell k (some other centre closer by > TH)
# R4
best = (9, None)
for s in range(NST):
    l, k = 0, int(rng.integers(1, 3))
    x0 = np.r_[P[l][:2] * rng.uniform(0, 0.4), rng.normal(size=2) * 0.3]; z0 = np.r_[P[k][:2] * rng.uniform(0.3, 0.9), -x0[2:] * 0.5]
    def cs(v):
        x, z, t = v[:4], v[4:8], 1e-7
        return np.r_[om(x, t), om(z, t), x[2:] @ x[2:] - B2 - t, B2 - z[2:] @ z[2:] - t, incell(x, l, t), incell(z, k, t), outthick(x, k, t),
                     ((x - z) ** 2).sum() - T2 - t, 1 - ((x - z) ** 2).sum() - t]
    r = minimize(lambda v: v[:2] @ v[:2], np.r_[x0, z0], constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
    if cs(r.x).min() > -1e-9 and np.sqrt(r.x[:2] @ r.x[:2]) < best[0]: best = (np.sqrt(r.x[:2] @ r.x[:2]), r.x)
v = best[1]
print(f'R4: smallest |u_x| of a patch point losing a contact colour: {best[0]:.4f}' + (f'  (|b_x| {np.linalg.norm(v[2:4]):.3f}, z u {np.round(v[4:6], 3)}, |b_z| {np.linalg.norm(v[6:8]):.3f})' if v is not None else ''), flush=True)
# R3
best = (-1, None)
for s in range(NST):
    l = 0; ks = [1, 2]
    ang = rng.uniform(0, 2 * np.pi)
    x0 = np.r_[P[l][:2] * 0.8 + rng.normal(size=2) * 0.05, 0.3 * np.cos(ang), 0.3 * np.sin(ang)]
    y0 = np.r_[P[l][:2] * 0.2 + rng.normal(size=2) * 0.05, -0.4 * np.cos(ang), -0.4 * np.sin(ang)]
    Z0 = [np.r_[P[k][:2] * 0.8, -x0[2:] * 0.5] for k in ks] + [np.r_[P[k][:2] * 0.8, -y0[2:] * 0.5] for k in ks]
    v0 = np.r_[x0, y0, np.concatenate(Z0), 0.0]
    def cs(v):
        x, y, t = v[:4], v[4:8], v[-1]; Z = [v[8 + 4 * i: 12 + 4 * i] for i in range(4)]
        G = [x, y] + Z; out = []
        for p in G: out += list(om(p, t))
        for i in range(len(G)):
            for j in range(i + 1, len(G)): out.append(1 - ((G[i] - G[j]) ** 2).sum() - t)
        out += [x[2:] @ x[2:] - B2 - t, y[2:] @ y[2:] - B2 - t] + list(incell(x, l, t)) + list(incell(y, l, t)) + [((x - y) ** 2).sum() - T2 - t]
        for i, (p, k) in enumerate([(x, 1), (x, 2), (y, 1), (y, 2)]):
            z = Z[i]; out += [B2 - z[2:] @ z[2:] - t] + list(incell(z, k, t)) + [((p - z) ** 2).sum() - T2 - t]
        return np.array(out)
    r = minimize(lambda v: -v[-1], v0, constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 800, 'ftol': 1e-13})
    if cs(r.x).min() > -1e-9 and r.x[-1] > best[0]: best = (r.x[-1], r.x)
print(f'R3: best slack of a same-cell far pair whose points both lost both other colours: {best[0]:.6f} ' + ('(REALISABLE -> R3 FALSE)' if best[0] > 0 else '(none found)'), flush=True)
if best[1] is not None and best[0] > 0:
    v = best[1]; print('   x', np.round(v[:4], 4), 'y', np.round(v[4:8], 4))
