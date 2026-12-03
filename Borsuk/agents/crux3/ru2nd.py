#!/usr/bin/env python3
"""ru2nd.py (agent crux3): second-order union-bound quantities for the RU rule.  Over NROT Haar rotations (threshold T):
E1 = E[N] (N = # bad cells), E2 = E[C(N,2)] (pairs of bad cells), P1 = P(N = 1), F1 = P(N = 1 and RU fails),
W = E[# witness triples on N = 1 rotations] where a witness triple = (bad pair (x,y) in the bad cell, a conflict (a,z) for moving side
A, a conflict (b,w) for moving side B) — RU can fail at N = 1 only if such triples exist (and 'move all' fails); counted as
(#bad pairs) × (#A-conflicts) × (#B-conflicts).  The second-order bound P(RU fails) <= E2 + P(N = 1 and some A- and B-conflict) <= E2 + W.
Usage: ru2nd.py T NROT SEED FILE..."""
import sys, json, numpy as np
from fractions import Fraction as Fr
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
rng = np.random.default_rng(seed)
for fn in sys.argv[4:]:
    X = load(fn); n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1))
    M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    sN = sN2 = p1 = f1 = 0; W = 0.0; pAB = 0
    for q in range(NROT):
        S = X @ (V5 @ H[q].T).T; order = np.argsort(-S, 1); c1 = order[:, 0]; c2 = order[:, 1]
        same = c1[I] == c1[J2]; cells = sorted(set(c1[I[same]].tolist())); N = len(cells)
        sN += N; sN2 += N * (N - 1) / 2
        if N != 1: continue
        p1 += 1; k = cells[0]; e = list(zip(I[same].tolist(), J2[same].tolist())); nodes = sorted(set(I[same].tolist()) | set(J2[same].tolist()))
        col = bip(nodes, e)
        if col is None: f1 += 1; continue
        A = [v for v in nodes if col[v] == 0]; B = [v for v in nodes if col[v] == 1]
        def conflicts(mv):
            c = c1.copy(); c[mv] = c2[mv]; return int(np.sum(c[I] == c[J2]))
        cA, cB, cAll = conflicts(A), conflicts(B), conflicts(nodes)
        fail = cA > 0 and cB > 0 and cAll > 0; f1 += fail
        pAB += (cA > 0 and cB > 0); W += len(e) * cA * cB
    print(json.dumps({'set': fn.split('/')[-1], 'n': n, 'T': T, 'E1': round(sN / NROT, 3), 'E2': round(sN2 / NROT, 3), 'P1': round(p1 / NROT, 3), 'P(N=1,A&B conflict)': round(pAB / NROT, 3), 'F1': round(f1 / NROT, 3), 'W': round(W / NROT, 2), 'bound_E2+PAB': round(sN2 / NROT + pAB / NROT, 3)}), flush=True)
