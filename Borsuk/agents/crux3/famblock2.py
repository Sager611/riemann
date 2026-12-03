#!/usr/bin/env python3
"""famblock2.py (agent crux3): scaffolded blocking search for a finite family F.  From an exact set S that blocks some members (an exact
unit pair in one closed cell), take one blocking pair per blocked member (with its cell); for the unblocked members try every cell
assignment (5^u) with random starts; SLSQP over all pairs (all points movable, starting from S's pairs) minimising t = max cross
distance² − 1 subject to: pairs ≥ TBLOCK apart and in their cells, points in Ω (slack 2e-4).  t ≤ 0 ⇒ a blocking set exists.
Usage: famblock2.py BODY.json FAMILY.json SET.json STARTS SEED [TBLOCK]"""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
B = json.load(open(sys.argv[1])); F = [np.array(V) for V in json.load(open(sys.argv[2]))['family']]; S = json.load(open(sys.argv[3]))
STARTS, seed = int(sys.argv[4]), int(sys.argv[5]); TB2 = (float(sys.argv[6]) if len(sys.argv) > 6 else 1.0) ** 2
rng = np.random.default_rng(seed); P = np.array(B['P'], float); r = float(np.mean((P ** 2).sum(1)))
X = np.array([[float(Fr(c)) for c in p] for p in S['points']]); U = [tuple(u) for u in S['unit_pairs']]
init = []; cells = []; unb = []
for f, V in enumerate(F):
    Sv = X @ V.T; inc = Sv >= Sv.max(1)[:, None] - 1e-9; found = None
    for i, j in U:
        c = np.flatnonzero(inc[i] & inc[j])
        if len(c): found = (X[i], X[j], int(c[0])); break
    if found: init.append((found[0], found[1])); cells.append(found[2])
    else: init.append(None); cells.append(None); unb.append(f)
N = len(F); NP = 2 * N
def pt(z, i): return z[4 * i:4 * i + 4]
best = (np.inf, None, None)
for combo in itertools.product(range(5), repeat=len(unb)):
    ks = list(cells)
    for f, k in zip(unb, combo): ks[f] = k
    cs = []
    for i in range(NP):
        cs.append({'type': 'ineq', 'fun': (lambda z, i=i: r * (1 - 2e-4) - (pt(z, i) ** 2).sum())})
        for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - 2e-4 - ((pt(z, i) - p) ** 2).sum())})
    for f in range(N):
        V = F[f]; k = ks[f]
        for i in (2 * f, 2 * f + 1):
            for j in range(5):
                if j != k: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, V=V, k=k, j=j: pt(z, i) @ (V[k] - V[j]))})
        cs.append({'type': 'ineq', 'fun': (lambda z, f=f: ((pt(z, 2 * f) - pt(z, 2 * f + 1)) ** 2).sum() - TB2)})
    for i, j in itertools.combinations(range(NP), 2):
        if j == i + 1 and i % 2 == 0: continue
        cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[4 * NP] - ((pt(z, i) - pt(z, j)) ** 2).sum() + 1)})
    for st in range(STARTS):
        z0 = []
        for f in range(N):
            if init[f] is not None: z0 += [init[f][0], init[f][1]]
            else:
                a = X[rng.integers(len(X))]; z0 += [a, a + rng.normal(size=4) * 0.5]
        z0 = np.r_[np.array(z0).ravel(), 0.3]
        res = minimize(lambda z: z[4 * NP], z0, jac=lambda z: np.r_[np.zeros(4 * NP), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        z = res.x; viol = min(c['fun'](z) for c in cs)
        if viol > -1e-8 and z[4 * NP] < best[0]: best = (z[4 * NP], combo, z[:4 * NP].reshape(NP, 4).copy())
    if best[0] < -0.005: break
print(json.dumps({'family': N, 'scaffold_blocked': N - len(unb), 'unblocked_members': unb, 'TBLOCK': float(np.sqrt(TB2)), 'min_t': None if best[1] is None else round(float(best[0]), 4),
                  'verdict': 'BLOCKED' if best[0] <= 0 else 'not blocked from this scaffold'}), flush=True)
if best[2] is not None and best[0] <= 0: json.dump({'blocking_set': best[2].tolist(), 'cells_unblocked': list(best[1])}, open(sys.argv[3].replace('.json', '') + '_famblock2.json', 'w'))
