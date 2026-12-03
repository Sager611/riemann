r"""gw2_geom.py - necessary failure witness for Rule G' (decreasing |b|, preference 3 > own cell > 4 > other list colours) at r = 1/3,
T = 0.999, beta = 1/4.  x stuck ⇒ earlier (larger |b|) neighbours: a (colour 3), y1 (own colour, same cell as x; justified by an earlier
3-neighbour a1), y4 (colour 4; justified by an earlier 3-neighbour a4 and an earlier same-cell own-coloured v4, itself justified by an
earlier 3-neighbour a5); each other contact colour c of x deleted by an exterior cell-c point (|b| <= 1/4) or used by an earlier cell-c
point u_c coloured c (justified by an earlier 3-neighbour).  Witness points may coincide.  SLSQP feasibility, all cell / branch cases.
Usage: gw2_geom.py NSTART SEED [SAVE]"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NST, SEED = int(sys.argv[1]), int(sys.argv[2]); SAVE = len(sys.argv) > 3; rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = 0.998001; B2 = 1 / 16
def run(k4, branch):
    k = 0; others = [1, 2]
    names = ['x', 'a', 'y1', 'a1', 'y4', 'a4', 'v4', 'a5']
    cell = {'x': k, 'y1': k, 'y4': k4, 'v4': k4}
    far = [('x', 'a'), ('x', 'y1'), ('y1', 'a1'), ('x', 'y4'), ('y4', 'a4'), ('y4', 'v4'), ('v4', 'a5')]
    ge = [('a', 'x'), ('y1', 'x'), ('a1', 'y1'), ('y4', 'x'), ('a4', 'y4'), ('v4', 'y4'), ('a5', 'v4')]
    for c, br in zip(others, branch):
        u = f'u{c}'; names.append(u); cell[u] = c; far.append(('x', u))
        if br == 'early': au = f'au{c}'; names.append(au); far.append((u, au)); ge += [(u, 'x'), (au, u)]
    I = {nm: i for i, nm in enumerate(names)}; brmap = dict(zip([f'u{c}' for c in others], branch))
    def cons(v):
        X = v[:-1].reshape(len(names), 4); t = v[-1]; out = []
        bb = lambda nm: X[I[nm]][2:] @ X[I[nm]][2:]
        for nm in names:
            p = X[I[nm]]; out += [R * R - p @ p - t] + list(1 - ((p[None] - P) ** 2).sum(1) - t)
            if nm in cell:
                d = ((p[:2][None] - P[:, :2]) ** 2).sum(1); c = cell[nm]; out += [d[j] - d[c] - t for j in range(3) if j != c]
            if nm in brmap and brmap[nm] == 'del': out.append(B2 - bb(nm) - t)
            elif nm != 'x' or True: pass
        for i in range(len(names)):
            for j in range(i + 1, len(names)): out.append(1 - ((X[i] - X[j]) ** 2).sum() - t)
        for a_, b_ in far: out.append(((X[I[a_]] - X[I[b_]]) ** 2).sum() - T2 - t)
        out.append(bb('x') - B2 - t)
        for a_, b_ in ge: out.append(bb(a_) - bb(b_) - t)
        return np.array(out)
    best = (-9, None)
    for s in range(NST):
        X0 = []
        for nm in names:
            a = rng.uniform(0, 2 * np.pi); delb = nm in brmap and brmap[nm] == 'del'
            rb = rng.uniform(0.05, 0.25) if delb else rng.uniform(0.3, 0.55)
            c = cell.get(nm, int(rng.integers(3)))
            X0.append(np.r_[P[c][:2] * rng.uniform(0.05, 0.6), rb * np.cos(a), rb * np.sin(a)])
        v0 = np.r_[np.concatenate(X0), -0.2]
        r = minimize(lambda v: -v[-1], v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 1500, 'ftol': 1e-12})
        if cons(r.x).min() > -1e-8 and r.x[-1] > best[0]: best = (r.x[-1], r.x)
    return best, names
for k4 in range(3):
    for branch in (('del', 'del'), ('del', 'early'), ('early', 'early')):
        (val, v), names = run(k4, branch)
        print(f'y4 cell {k4}, other colours {branch}: best slack {val:.5f}' + ('  FEASIBLE' if val > 0 else ''), flush=True)
        if SAVE and val > 0:
            np.save(f'Borsuk/agents/open3b/out/gw2_{k4}_{branch[0]}{branch[1]}.npy', np.vstack([P, v[:-1].reshape(len(names), 4)]))
