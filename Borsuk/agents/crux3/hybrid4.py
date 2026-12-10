#!/usr/bin/env python3
"""hybrid4.py (agent crux3): seeds for the HYBRID rule test (ub38 NOTE §4: "pole fans first, Haar union bound on the rest").
Pole fan P_s (s = ±1): v_0 = s·n (n = e4, normal of the contact hyperplane x4 = 0), v_a = (√15/4) t_a − (s/4) n with t_a the
regular tetrahedron Procrustes-aligned to the contact directions (as ub38 polefan38.py).  A set DEFEATS P_s if some closed cell of
P_s holds a pair at distance ≥ 1.  We build exact witness quadruples: (a, b) with |a − b| = 1 exactly in one P_+ cell and (c, d)
with |c − d| = 1 in one P_− cell (cell membership with a float margin), all points strictly inside the ball, within 1 of every
contact and of each other — so every superset in the Open4 regime defeats both pole fans.  Writes START JSONs for ub4x.py
(contacts first, then a, b, c, d; KEEPFIRST=8 protects them from LNS).  Usage: hybrid4.py CONF NSEEDS SEED OUTPREFIX"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, numpy as np
from fractions import Fraction as Fr
CONF, NS, seed, OUTP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
saved = list(sys.argv); sys.argv = ['cert4u.py', '/dev/null', CONF, '1', '1', (_paths_os.path.join(_paths_tmp(), 'crux3_hyb'))]
src = open('Borsuk/agents/crux3/cert4u.py').read().split("Qf = np.array")[0].replace("Y = np.load(sys.argv[1])[:, :4];", "Y = None;")
g = {}; exec(compile(src, 'cert4u_head', 'exec'), g); sys.argv = saved
Q, R2 = g['Q'], g['R2']; rng = np.random.default_rng(seed); Rf = math.sqrt(float(R2)); P = np.array([[float(c) for c in q] for q in Q])
assert all(q[3] == 0 for q in Q)
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def fan(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
FP, FM = fan(1), fan(-1)
def cell(V, X):
    S = X @ V.T; o = np.sort(S, 1); return np.argmax(S, 1), o[:, -1] - o[:, -2]
def rat_unit(v, D=10 ** 7):
    v = np.asarray(v, float) / np.linalg.norm(v); sg = 1.0 if v[3] < 0.5 else -1.0; w = v.copy(); w[3] *= sg
    tt = [Fr(int(round(w[k] / (1 - w[3]) * D)), D) for k in range(3)]; n2 = sum(c * c for c in tt)
    u = [2 * c / (n2 + 1) for c in tt] + [(n2 - 1) / (n2 + 1)]; u[3] *= int(sg); return u
def inside(X):
    ok = (X * X).sum(1) < float(R2) * (1 - 1e-9)
    for q in P: ok &= ((X - q) ** 2).sum(1) <= 1 - 1e-9
    return ok
def pairs(V, N):     # candidate (a, b) with |a - b| = 1 in one cell of fan V
    A = rng.normal(size=(N, 4)); A /= np.linalg.norm(A, axis=1, keepdims=True); A *= Rf * rng.uniform(0.6, 1.0, (N, 1)) ** 0.5
    Uu = rng.normal(size=(N, 4)); Uu /= np.linalg.norm(Uu, axis=1, keepdims=True); Bb = A + Uu
    ok = inside(A) & inside(Bb); ca, ga = cell(V, A); cb, gb = cell(V, Bb); ok &= (ca == cb) & (ga > 1e-3) & (gb > 1e-3)
    return A[ok], Uu[ok]
out = []; tries = 0
while len(out) < NS and tries < 200:
    tries += 1
    Ap, Up = pairs(FP, 400000); Am, Um = pairs(FM, 400000)
    if len(Ap) == 0 or len(Am) == 0: continue
    for i in rng.permutation(len(Ap))[:200]:
        a, b = Ap[i], Ap[i] + Up[i]
        d1 = np.sqrt(((Am - a) ** 2).sum(1)); d2 = np.sqrt(((Am - b) ** 2).sum(1)); Bm = Am + Um
        d3 = np.sqrt(((Bm - a) ** 2).sum(1)); d4 = np.sqrt(((Bm - b) ** 2).sum(1))
        okj = np.flatnonzero((d1 <= 1 - 1e-6) & (d2 <= 1 - 1e-6) & (d3 <= 1 - 1e-6) & (d4 <= 1 - 1e-6))
        if len(okj) == 0: continue
        j = okj[rng.integers(len(okj))]
        # exactify
        D = 10 ** 12
        aE = [Fr(int(round(x * D)), D) for x in a * (1 - 1e-9)]; bE = [x + y for x, y in zip(aE, rat_unit(Up[i]))]
        cE = [Fr(int(round(x * D)), D) for x in Am[j] * (1 - 1e-9)]; dE = [x + y for x, y in zip(cE, rat_unit(Um[j]))]
        W = [aE, bE, cE, dE]; ok = all(sum(x * x for x in w) < R2 for w in W)
        ok &= all(sum((x - y) ** 2 for x, y in zip(w, q)) <= 1 for w in W for q in Q)
        d2E = lambda u, v: sum((x - y) ** 2 for x, y in zip(u, v))
        ok &= d2E(aE, bE) == 1 and d2E(cE, dE) == 1 and all(d2E(W[p], W[q2]) <= 1 for p in range(4) for q2 in range(p + 1, 4))
        Wf = np.array([[float(x) for x in w] for w in W]); cp, gp = cell(FP, Wf[:2]); cm, gm = cell(FM, Wf[2:])
        ok &= cp[0] == cp[1] and cm[0] == cm[1] and min(gp.min(), gm.min()) > 1e-4
        if not ok: continue
        pts = [list(q) for q in Q] + W
        J = {'R2': str(R2), 'conf': CONF, 'points': [[str(x) for x in p] for p in pts], 'unit_pairs': [[4, 5], [6, 7]],
             'witness': {'P_plus_cell': int(cp[0]), 'P_minus_cell': int(cm[0])}}
        fn = '%s_%d.json' % (OUTP, len(out)); json.dump(J, open(fn, 'w')); out.append(fn)
        if len(out) >= NS: break
print(json.dumps({'conf': CONF, 'seeds_written': out, 'tries': tries}), flush=True)
