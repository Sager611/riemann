r"""gw_geom.py - necessary witness for the first failure of the greedy-|b| extension (PATCH.md §10) at r = 1/3, T = 0.999, beta = 1/4.
Greedy: exterior frozen (Voronoi), patch points in decreasing |b| take the first free colour of [own cell, 3, 4, other list colours].
If x (cell k) is stuck (main branch: every earlier point used own/3/4): earlier y1 (cell k) far from x; earlier y2 coloured 3 (its own
colour blocked by an earlier same-cell z2); earlier y3 coloured 4 (own blocked by same-cell z3, colour 3 blocked by an earlier w3
coloured 3, whose own colour was blocked by a same-cell v3); and each other contact colour c of x is deleted by an exterior point of
cell c (|b| <= 1/4) or used by an earlier cell-c point (|b| >= |b_x|) far from x.  Search: SLSQP feasibility (max slack) with all
points + contacts pairwise <= 1 in Omega_3.  Cells of (x, y2, y3, w3) and the u-branches are enumerated.  Usage: gw_geom.py NSTART SEED"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16
names = ['x', 'y1', 'y2', 'z2', 'y3', 'z3', 'w3', 'v3', 'ua', 'ub']
def run(k2, k3, kw, branch):
    k = 0; others = [1, 2]
    cell = {'x': k, 'y1': k, 'y2': k2, 'z2': k2, 'y3': k3, 'z3': k3, 'w3': kw, 'v3': kw, 'ua': others[0], 'ub': others[1]}
    far = [('x', 'y1'), ('x', 'y2'), ('y2', 'z2'), ('x', 'y3'), ('y3', 'z3'), ('y3', 'w3'), ('w3', 'v3'), ('x', 'ua'), ('x', 'ub')]
    ge = [('y1', 'x'), ('y2', 'x'), ('y3', 'x'), ('z2', 'y2'), ('z3', 'y3'), ('w3', 'y3'), ('v3', 'w3')]   # |b_first| >= |b_second|
    I = {nm: i for i, nm in enumerate(names)}
    def cons(v):
        X = v[:-1].reshape(len(names), 4); t = v[-1]; out = []
        for nm in names:
            p = X[I[nm]]; out += [R * R - p @ p - t] + list(1 - ((p[None] - P) ** 2).sum(1) - t)
            d = ((p[:2][None] - P[:, :2]) ** 2).sum(1); c = cell[nm]; out += [d[j] - d[c] - t for j in range(3) if j != c]
        for i in range(len(names)):
            for j in range(i + 1, len(names)): out.append(1 - ((X[i] - X[j]) ** 2).sum() - t)
        for a, b in far: out.append(((X[I[a]] - X[I[b]]) ** 2).sum() - T2 - t)
        bb = lambda nm: X[I[nm]][2:] @ X[I[nm]][2:]
        out.append(bb('x') - B2 - t)
        for a, b in ge: out.append(bb(a) - bb(b) - t)
        for nm, br in zip(('ua', 'ub'), branch):
            out.append((B2 - bb(nm) - t) if br == 'del' else (bb(nm) - bb('x') - t))
        return np.array(out)
    best = (-9, None)
    for s in range(NST):
        X0 = []
        for nm in names:
            a = rng.uniform(0, 2 * np.pi); rb = rng.uniform(0.05, 0.25) if (nm in ('ua', 'ub') and branch[('ua', 'ub').index(nm)] == 'del') else rng.uniform(0.3, 0.55)
            X0.append(np.r_[P[cell[nm]][:2] * rng.uniform(0.05, 0.6), rb * np.cos(a), rb * np.sin(a)])
        v0 = np.r_[np.concatenate(X0), -0.2]
        r = minimize(lambda v: -v[-1], v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 1500, 'ftol': 1e-12})
        c = cons(r.x).min()
        if c > -1e-8 and r.x[-1] > best[0]: best = (r.x[-1], r.x)
    return best
results = []; saved = 0
import os
for k2, k3, kw in itertools.product(range(3), repeat=3):
    for branch in (('del', 'del'), ('del', 'early'), ('early', 'early')):
        val, v = run(k2, k3, kw, branch)
        results.append((val, k2, k3, kw, branch))
        if val > 0 and os.environ.get('SAVE'):
            np.save(f'Borsuk/agents/open3b/out/gw_{k2}{k3}{kw}_{branch[0]}{branch[1]}.npy', np.vstack([P, v[:-1].reshape(len(names), 4)])); saved += 1
        print(f'cells y2 {k2}, y3 {k3}, w3 {kw}, other colours {branch}: best slack {val:.5f}' + ('  FEASIBLE' if val > 0 else ''), flush=True)
results.sort(reverse=True)
print('BEST', results[0])
