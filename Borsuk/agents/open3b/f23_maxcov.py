"""f23_maxcov.py - adversary for F23 (open3b, P-F23): pool of exact 'lens units' (y, partners y − u for u in a sample of its crux lens,
optionally shrunk toward ŷ by factor SH), blocked sets on the three circles {k0} × φ-grid, pairwise compatibility (all cross distances <= 1),
greedy + random-restart local search maximising the coverage of the WORST circle (a body blocks F23 iff it covers all three circles).
Usage: f23_maxcov.py NU NP STEP SH(comma list) RESTARTS"""
import sys, os, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
exec(open('Borsuk/agents/open3b/f23.py').read().split('# test bodies')[0].replace('STEP, NA = float(sys.argv[1]), int(sys.argv[2])', 'STEP = 0; NA = 0'))
NU, NPS, STEP = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); SHS = [float(x) for x in sys.argv[4].split(',')]; RST = int(sys.argv[5])
rng = np.random.default_rng(9)
Y0 = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy'); Y0 = Y0[np.linalg.norm(Y0, axis=1) >= 0.5][:NU]
units = []
for y in Y0:
    D_ = y[None] - P; A = np.vstack([y[None], D_]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D_ * D_, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(400 * NPS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:NPS]
    if len(U) < 5: continue
    for sh in SHS:
        W = c[None] + sh * (U - (U @ c)[:, None] * c[None]) if sh < 1 else U.copy()     # shrink toward ŷ (tangential scaling), renormalise
        W /= np.linalg.norm(W, axis=1, keepdims=True)
        ok = np.all((y[None] - W) @ A.T * 0 + 1 > 0, 1)                                 # (shrunk directions stay in the lens: lens is convex around ŷ)
        Z = y[None] - W
        okz = (np.sum(Z * Z, 1) <= R * R + 1e-12) & np.all(((Z[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
        W, Z = W[okz], Z[okz]
        if len(W) < 5: continue
        dirs = np.vstack([W, (y / R)[None]]) if abs(np.linalg.norm(y) - R) < 1e-9 else W
        units.append((y, Z, dirs))
print(f'{len(units)} units', flush=True)
grid = np.arange(0, 360, STEP); NG_ = len(grid)
allp = np.vstack([u[2] for u in units]); ix = np.repeat(np.arange(len(units)), [len(u[2]) for u in units])
B = np.zeros((len(units), 3 * NG_), bool)
for k0 in range(3):
    for t, phi in enumerate(grid):
        V = frame23(k0, phi); caps = caps_for(V, k0); pn = make_pn(V)
        sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)
        for k, (cc, rho) in enumerate(caps): sl[:, k] = np.maximum(sl[:, k], rho - np.degrees(np.arccos(np.clip(allp @ PH[cc], -1, 1))))
        cs = np.full((len(units), 5), np.inf); np.minimum.at(cs, ix, sl); B[:, k0 * NG_ + t] = cs.max(1) <= 0
print('single-unit worst-circle coverage max', round(max(min(B[i, k*NG_:(k+1)*NG_].mean() for k in range(3)) for i in range(len(units))), 3),
      ' single-unit total coverage max', round(B.mean(1).max(), 3), flush=True)
# compatibility
pts = [np.vstack([u[0][None], u[1]]) for u in units]; n = len(units); C = np.ones((n, n), bool)
for i in range(n):
    for j in range(i + 1, n):
        C[i, j] = C[j, i] = c3b.dist2(pts[i], pts[j]).max() <= 1 + 1e-9
print('conflict density', round(1 - C[np.triu_indices(n, 1)].mean(), 3), flush=True)
def worst(S):
    if not S: return 0.0
    cov = B[S].any(0); return min(cov[k * NG_:(k + 1) * NG_].mean() for k in range(3))
best = (0, [])
useful = np.flatnonzero(B.any(1))
for rs in range(RST):
    S = []; cand = list(rng.permutation(useful))
    while True:
        gains = [(worst(S + [c]) + 1e-3 * B[c].mean(), c) for c in cand if all(C[c, s] for s in S)]
        if not gains: break
        g, c = max(gains)
        if g <= worst(S) + 1e-12 and S: break
        S.append(c); cand.remove(c)
    if worst(S) > best[0]: best = (worst(S), S)
cov = B[best[1]].any(0)
print(f'best compatible set: {len(best[1])} units, worst-circle coverage {best[0]:.3f}; per circle {[round(cov[k*NG_:(k+1)*NG_].mean(), 3) for k in range(3)]}', flush=True)
