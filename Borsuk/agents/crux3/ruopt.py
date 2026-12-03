#!/usr/bin/env python3
"""ruopt.py (agent crux3): how close do RU / RUS get to the best colouring on certified obstruction sets?  For each threshold T (descending),
scan NROT Haar rotations; report the fraction of rotations where the plain fan, RU, RUS succeed (RUS = SAT recolouring of bad cells only).
Usage: ruopt.py NROT SEED T1,T2,... FILE"""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical195
NROT, seed = int(sys.argv[1]), int(sys.argv[2]); Ts = [float(t) for t in sys.argv[3].split(',')]; fn = sys.argv[4]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
J = json.load(open(fn)); X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); X = X / 3e16 if np.abs(X).max() > 10 else X
n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
rng = np.random.default_rng(seed); M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
ORD = [np.argsort(-(X @ (V5 @ H[q].T).T), 1) for q in range(NROT)]
def bip(nodes, edges):
    adj = {v: [] for v in nodes}
    for x, y in edges: adj[x].append(y); adj[y].append(x)
    col = {}
    for s in nodes:
        if s in col: continue
        col[s] = 0; st = [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if w not in col: col[w] = 1 - col[v]; st.append(w)
                elif col[w] == col[v]: return None
    return col
def sat_ok(E, fixed, free):
    idx = {p: k for k, p in enumerate(free)}; s = Cadical195()
    for p in free: s.add_clause([5 * idx[p] + c + 1 for c in range(5)])
    for (i, j) in E:
        fi, fj = i in idx, j in idx
        if fi and fj:
            for c in range(5): s.add_clause([-(5 * idx[i] + c + 1), -(5 * idx[j] + c + 1)])
        elif fi: s.add_clause([-(5 * idx[i] + fixed[j] + 1)])
        elif fj: s.add_clause([-(5 * idx[j] + fixed[i] + 1)])
        elif fixed[i] == fixed[j]: s.delete(); return False
    ok = s.solve(); s.delete(); return bool(ok)
for T in Ts:
    I, J2 = np.nonzero(np.triu(D >= T, 1)); E = list(zip(I.tolist(), J2.tolist())); f = ru = rus = 0
    for q in range(NROT):
        o = ORD[q]; c1 = o[:, 0]; same = c1[I] == c1[J2]
        if not same.any(): f += 1; ru += 1; rus += 1; continue
        cells = sorted(set(c1[I[same]].tolist())); opts = []
        for k in cells:
            sel = same & (c1[I] == k); e = list(zip(I[sel].tolist(), J2[sel].tolist())); nodes = sorted(set(I[sel].tolist()) | set(J2[sel].tolist()))
            col = bip(nodes, e); opts.append([nodes] if col is None else [[v for v in nodes if col[v] == 0], [v for v in nodes if col[v] == 1], nodes])
        ok = False
        if len(opts) <= 4:
            for ch in itertools.product(*opts):
                c = c1.copy()
                for mv in ch: c[mv] = o[mv, 1]
                if not np.any(c[I] == c[J2]): ok = True; break
        ru += ok
        if ok: rus += 1
        else: rus += sat_ok(E, c1.tolist(), [i for i in range(n) if c1[i] in cells])
    print(json.dumps({'set': fn.split('/')[-1], 'n': n, 'T': T, 'NROT': NROT, 'fan': f, 'RU': ru, 'RUS': rus}), flush=True)
