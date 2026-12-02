#!/usr/bin/env python3
"""cex4: symmetric (C3 x C_n) optimisation adversary against TRI2.  Seeds (t, d, phi) of contact-0 neighbours; X = contacts +
C3 x C_n orbits.  Designated edge orbits (i, j, k, lo, hi): y = seed i at contact 0, z = C3-image of seed j at contact 1 rotated
by 360k/n, |y - z| = 1 and b-angle difference (phi_z - phi_y) mod 360 in [lo, hi].  All pairs <= 1.  Then crux's TRI2 check.
Usage: sym_opt.py PATTERN_JSON n STARTS SEED [NUMIN]"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/cex4')
from sym_tri2 import coords, build, adj, tri2_choice
pat = json.load(open(sys.argv[1])); n = int(sys.argv[2]); NS, seed = int(sys.argv[3]), int(sys.argv[4]); NUMIN = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3
m = pat['m']; E = pat['edges']; rng = np.random.default_rng(seed)
def img(c, t, d, ph): return coords(c, 1 - t if c == 1 else t, d, ph)
def orbit_pts(v):
    S = v.reshape(m, 3); out = []
    for i in range(m):
        t, d, ph = S[i]
        for c in range(3):
            for k in range(n): out.append(img(c, t, d, ph + 2 * np.pi * k / n))
    return np.array(out)
P0 = build([], 1, False)
def nu2(t, d):
    mu = np.array([-d, (1 + d) * (1 - t), (1 + d) * t]); return 1 - 2 * d - mu @ mu
def cons_eq(v):
    S = v[:-1].reshape(m, 3); out = []
    for (i, j, k, lo, hi) in E:
        y = img(0, *S[i]); z = img(1, S[j][0], S[j][1], S[j][2] + 2 * np.pi * k / n); out.append(((y - z) ** 2).sum() - 1)
    return np.array(out)
def cons_ineq(v):
    S = v[:-1].reshape(m, 3); mg = v[-1]; X = np.vstack([P0, orbit_pts(v[:-1])])
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); iu = np.triu_indices(len(X), 1); out = list(1 + 1e-12 - D2[iu])
    for i in range(m): out.append(nu2(S[i][0], S[i][1]) - NUMIN)
    for (i, j, k, lo, hi) in E:
        dl = np.degrees(S[j][2] + 2 * np.pi * k / n - S[i][2]) % 360; out += [dl - lo - mg, hi - dl - mg]
    return np.array(out)
best = None; fails = []
for s in range(NS):
    v0 = []
    for i in range(m): v0 += [rng.uniform(0, 1), rng.choice([0.0, rng.uniform(0, 0.05), rng.uniform(0, 0.15)]), rng.uniform(0, 2 * np.pi)]
    v0 = np.array(v0 + [0.0]); bnds = [(0, 1), (0, 0.3), (None, None)] * m + [(None, 30)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': cons_eq}, {'type': 'ineq', 'fun': cons_ineq}], options={'maxiter': 400, 'ftol': 1e-12})
    ok = np.abs(cons_eq(res.x)).max() < 1e-9 and cons_ineq(res.x).min() > -1e-9
    if not ok: fails.append((float(np.abs(cons_eq(res.x)).max()), float(cons_ineq(res.x).min())))
    if ok:
        X = np.vstack([P0, orbit_pts(res.x[:-1])]); A, D2 = adj(X); ch = tri2_choice(X, A)
        rec = {'start': s, 'margin': round(float(res.x[-1]), 3), 'N': len(X), 'edges': int(A.sum() // 2), 'maxdist': round(float(np.sqrt(D2.max())), 9), 'tri2_choice': None if ch is None else [int(ch[0]), int(ch[1]), round(float(ch[2]), 2), int(ch[3])], 'seeds': np.round(res.x[:-1], 6).tolist()}
        print(json.dumps(rec), flush=True)
        if ch is None: np.save('Borsuk/agents/cex4/out/tri2cex_%s_%d.npy' % (pat.get('name', 'x'), s), X); break
fails.sort(key=lambda f: max(f[0], -f[1]))
print(json.dumps({'feasible_found': best is not None, 'n_fail': len(fails), 'best_fail (eq viol, min ineq)': fails[:3]}))
