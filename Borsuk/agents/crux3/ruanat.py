#!/usr/bin/env python3
"""ruanat.py (agent crux3): anatomy of RU failures (fanrepair2 rule) + two extended repairs.
RU3: each moved point may take its 2nd or 3rd cell (greedy, first conflict-free with already fixed points), sides as in RU.
RUS: SAT recolouring restricted to the points of bad cells (fanrepair.py 'rep').
Usage: ruanat.py T NROT SEED FILE..."""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from pysat.solvers import Cadical195
T, NROT, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def load(fn):
    J = json.load(open(fn))
    if 'points_float' in J: return np.array(J['points_float'])
    if 'SCALE' in J: S = Fr(J['SCALE']); return np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); return X / 3e16 if np.abs(X).max() > 10 else X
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
def sat_ok(n, E, fixed, free):
    idx = {p: k for k, p in enumerate(free)}; s = Cadical195()
    for p in free:
        b = 5 * idx[p]; s.add_clause([b + c + 1 for c in range(5)])
    for (i, j) in E:
        fi, fj = i in idx, j in idx
        if fi and fj:
            for c in range(5): s.add_clause([-(5 * idx[i] + c + 1), -(5 * idx[j] + c + 1)])
        elif fi: s.add_clause([-(5 * idx[i] + fixed[j] + 1)])
        elif fj: s.add_clause([-(5 * idx[j] + fixed[i] + 1)])
        elif fixed[i] == fixed[j]: s.delete(); return False
    ok = s.solve(); s.delete(); return bool(ok)
rng = np.random.default_rng(seed)
for fn in sys.argv[4:]:
    X = load(fn); n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1)); E = list(zip(I.tolist(), J2.tolist()))
    nb = [[] for _ in range(n)]
    for i, j in E: nb[i].append(j); nb[j].append(i)
    M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    cnt = {'rot': NROT, 'fan': 0, 'RU': 0, 'RU3': 0, 'RUS': 0}; fails = []
    for q in range(NROT):
        S = X @ (V5 @ H[q].T).T; order = np.argsort(-S, 1); c1 = order[:, 0].copy()
        same = c1[I] == c1[J2]
        if not same.any():
            for k in ('fan', 'RU', 'RU3', 'RUS'): cnt[k] += 1
            continue
        cells = sorted(set(c1[I[same]].tolist())); opts = []
        for k in cells:
            sel = same & (c1[I] == k); e = list(zip(I[sel].tolist(), J2[sel].tolist())); nodes = sorted(set(I[sel].tolist()) | set(J2[sel].tolist()))
            col = bip(nodes, e); opts.append([nodes] if col is None else [[v for v in nodes if col[v] == 0], [v for v in nodes if col[v] == 1], nodes])
        ok2 = ok3 = False; why = []
        for ch in itertools.product(*opts):
            c = c1.copy(); mv = [v for part in ch for v in part]
            c[mv] = order[mv, 1]
            conf = np.flatnonzero(c[I] == c[J2])
            if len(conf) == 0: ok2 = True; break
            # RU3: try 3rd choice for moved points involved in conflicts, greedily
            c3 = c.copy()
            for v in mv:
                for choice in (1, 2, 3):
                    cc = order[v, choice]
                    if all(c3[w] != cc for w in nb[v]): c3[v] = cc; break
            if not np.any(c3[I] == c3[J2]): ok3 = True
            why.append(len(conf))
        cnt['RU'] += ok2; cnt['RU3'] += ok2 or ok3
        free = [i for i in range(n) if c1[i] in cells]
        rs = ok2 or ok3 or sat_ok(n, E, c1.tolist(), free); cnt['RUS'] += rs
        if not ok2: fails.append({'N': len(cells), 'sides': [[len(o) for o in op] for op in opts], 'min_conflicts': min(why) if why else None})
    out = {'set': fn.split('/')[-1], 'n': n, 'T': T}
    out.update({k: round(v / NROT, 3) for k, v in cnt.items() if k != 'rot'})
    out['fail_examples'] = fails[:4]
    print(json.dumps(out), flush=True)
