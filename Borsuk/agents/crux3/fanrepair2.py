#!/usr/bin/env python3
"""fanrepair2.py (agent crux3): SIMPLE patch extension for central fans ("runner-up repair").  For X and a Haar rotation Q: primary cell
= argmax <x, Qv_k>, runner-up = second argmax.  Bad pairs = pairs at distance >= T in one primary cell.  In each bad cell the bad pairs
form a graph G_k; if G_k is bipartite with sides A, B, the repair moves side A or side B (one choice per bad cell) to their runner-up
cells; success if no class then holds a pair at distance >= T.  Also tries moving all involved points.  Reports P(success) of the
deterministic rule 'fan, then runner-up repair' (any of the tried choices), next to P_good of the plain fan.
Usage: fanrepair2.py T NROT SEED FILE..."""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
T, NROT, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def load(fn):
    if fn.endswith('.npy'): return np.load(fn)[:, :4]
    J = json.load(open(fn))
    if 'points_float' in J: return np.array(J['points_float'])
    if 'SCALE' in J: S = Fr(J['SCALE']); return np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); return X / 3e16 if np.abs(X).max() > 10 else X
def bipart(nodes, edges):
    adj = {v: [] for v in nodes}
    for a, b in edges: adj[a].append(b); adj[b].append(a)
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
rng = np.random.default_rng(seed)
for fn in sys.argv[4:]:
    X = load(fn); n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1))
    M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    good = succ = nonbip = 0; byN = {}
    for q in range(NROT):
        S = X @ (V5 @ H[q].T).T; order = np.argsort(-S, 1); c1 = order[:, 0].copy(); c2 = order[:, 1]
        same = c1[I] == c1[J2]
        if not same.any(): good += 1; succ += 1; byN.setdefault(0, [0, 0]); byN[0][0] += 1; byN[0][1] += 1; continue
        cells = sorted(set(c1[I[same]].tolist())); N = len(cells); byN.setdefault(N, [0, 0]); byN[N][0] += 1
        opts = []
        for k in cells:
            sel = same & (c1[I] == k); edges = list(zip(I[sel].tolist(), J2[sel].tolist())); nodes = sorted(set(I[sel].tolist()) | set(J2[sel].tolist()))
            col = bipart(nodes, edges)
            o = [nodes]
            if col is not None: o = [[v for v in nodes if col[v] == 0], [v for v in nodes if col[v] == 1], nodes]
            else: nonbip += 1
            opts.append(o)
        ok = False
        for choice in itertools.product(*opts):
            c = c1.copy()
            for mv in choice: c[mv] = c2[mv]
            if not np.any(c[I] == c[J2]): ok = True; break
        succ += ok; byN[N][1] += ok
    out = {'set': fn.split('/')[-1], 'n': n, 'T': T, 'P_good_fan': round(good / NROT, 3), 'P_success_runnerup': round(succ / NROT, 3), 'nonbipartite_cells': nonbip}
    for N in sorted(byN):
        if N: out['N%d' % N] = '%d/%d' % (byN[N][1], byN[N][0])
    print(json.dumps(out), flush=True)
