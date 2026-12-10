#!/usr/bin/env python3
"""hybrid4b.py (agent crux3): exact witness seeds for sets that DEFEAT BOTH POLE FANS (ub38 NOTE §4 hybrid "pole fans first, Haar
union bound on the rest").  Pole fan P_s: v_0 = s·n (n = e4 = normal of the contact hyperplane x4 = 0), v_a = (√15/4) t_a − (s/4) n,
t_a the regular tetrahedron Procrustes-aligned to the contact directions (ub38 polefan38.py).  SLSQP (as ub38 dich38.py, with
margins): a, b in one cell k_a of P_+ with |a − b| ≥ 1, c, d in one cell k_b of P_−, all in Ω with slack, minimising the max cross
distance².  Exactify: a, c rounded; b = a + u, d = c + u' with exact rational unit vectors along (b − a), (d − c) (the segment stays in
the convex cell and in Ω).  Exact checks in Fractions; cell membership in floats with margin.  Writes START JSONs (contacts, a, b, c, d;
unit pairs (4,5), (6,7)) for ub4x.py with KEEPFIRST=8.  Usage: hybrid4b.py CONF NSEEDS NSTART SEED OUTPREFIX"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
CONF, NS, NST, seed, OUTP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
saved = list(sys.argv); sys.argv = ['cert4u.py', '/dev/null', CONF, '1', '1', (_paths_os.path.join(_paths_tmp(), 'crux3_hyb'))]
src = open('Borsuk/agents/crux3/cert4u.py').read().split("Qf = np.array")[0].replace("Y = np.load(sys.argv[1])[:, :4];", "Y = None;")
g = {}; exec(compile(src, 'cert4u_head', 'exec'), g); sys.argv = saved
Q, R2 = g['Q'], g['R2']; rng = np.random.default_rng(seed); r = float(R2); P = np.array([[float(c) for c in q] for q in Q])
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
VA, VB = fan(1.0), fan(-1.0)
DL, DC = 2e-4, 2e-3          # slack in Omega, margin in cells
def omega(i):
    cs = [{'type': 'ineq', 'fun': (lambda z, i=i: r * (1 - DL) - (z[4 * i:4 * i + 4] ** 2).sum())}]
    for p in P: cs.append({'type': 'ineq', 'fun': (lambda z, i=i, p=p: 1 - DL - ((z[4 * i:4 * i + 4] - p) ** 2).sum())})
    return cs
def incell(i, V, k):
    return [{'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[4 * i:4 * i + 4] @ (V[k] - V[j]) - DC)} for j in range(5) if j != k]
def rat_unit(v, D=10 ** 7):
    v = np.asarray(v, float) / np.linalg.norm(v); sg = 1.0 if v[3] < 0.5 else -1.0; w = v.copy(); w[3] *= sg
    tt = [Fr(int(round(w[k] / (1 - w[3]) * D)), D) for k in range(3)]; n2 = sum(c * c for c in tt)
    u = [2 * c / (n2 + 1) for c in tt] + [(n2 - 1) / (n2 + 1)]; u[3] *= int(sg); return u
d2E = lambda u, v: sum((x - y) ** 2 for x, y in zip(u, v))
def cellf(V, x): s = V @ x; o = np.sort(s); return int(np.argmax(s)), o[-1] - o[-2]
out = []; stats = []
pairs = [(ka, kb) for ka in range(5) for kb in range(5)]
for trial in range(NST):
    ka, kb = pairs[rng.integers(len(pairs))]
    cs = omega(0) + omega(1) + omega(2) + omega(3) + incell(0, VA, ka) + incell(1, VA, ka) + incell(2, VB, kb) + incell(3, VB, kb)
    cs.append({'type': 'ineq', 'fun': lambda z: ((z[0:4] - z[4:8]) ** 2).sum() - 1})
    cs.append({'type': 'ineq', 'fun': lambda z: ((z[8:12] - z[12:16]) ** 2).sum() - 1})
    for (i, j) in [(0, 2), (0, 3), (1, 2), (1, 3)]:
        cs.append({'type': 'ineq', 'fun': (lambda z, i=i, j=j: z[16] - ((z[4 * i:4 * i + 4] - z[4 * j:4 * j + 4]) ** 2).sum() + 1)})
    z0 = np.r_[rng.normal(size=16) * 0.35, 0.5]
    res = minimize(lambda z: z[16], z0, jac=lambda z: np.r_[np.zeros(16), 1.0], constraints=cs, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-12})
    z = res.x; viol = min(c['fun'](z) for c in cs)
    if viol < -1e-9 or z[16] > -0.01: continue
    a, b, c, d = z[0:4], z[4:8], z[8:12], z[12:16]
    D = 10 ** 12
    aE = [Fr(int(round(x * D)), D) for x in a]; bE = [x + y for x, y in zip(aE, rat_unit(b - a))]
    cE = [Fr(int(round(x * D)), D) for x in c]; dE = [x + y for x, y in zip(cE, rat_unit(d - c))]
    W = [aE, bE, cE, dE]
    ok = all(sum(x * x for x in w) < R2 for w in W) and all(d2E(w, q) <= 1 for w in W for q in Q)
    ok = ok and d2E(aE, bE) == 1 and d2E(cE, dE) == 1 and all(d2E(W[p], W[q2]) <= 1 for p in range(4) for q2 in range(p + 1, 4))
    Wf = [np.array([float(x) for x in w]) for w in W]
    ca, ga = cellf(VA, Wf[0]); cb, gb = cellf(VA, Wf[1]); cc, gc = cellf(VB, Wf[2]); cd, gd = cellf(VB, Wf[3])
    ok = ok and ca == cb and cc == cd and min(ga, gb, gc, gd) > 1e-6
    if not ok: continue
    pts = [list(q) for q in Q] + W
    J = {'R2': str(R2), 'conf': CONF, 'points': [[str(x) for x in p] for p in pts], 'unit_pairs': [[4, 5], [6, 7]],
         'witness': {'P_plus_cell': ca, 'P_minus_cell': cc, 'max_cross_d2': round(1 + float(z[16]), 4)}}
    fn = '%s_%d.json' % (OUTP, len(out)); json.dump(J, open(fn, 'w')); out.append(fn); stats.append((ka, kb, round(1 + float(z[16]), 3), [round(float(x), 2) for x in np.r_[a[3], b[3], c[3], d[3]]]))
    if len(out) >= NS: break
print(json.dumps({'conf': CONF, 'written': len(out), 'trials': trial + 1, 'witness_cells_crossd2_x4s': stats}), flush=True)
