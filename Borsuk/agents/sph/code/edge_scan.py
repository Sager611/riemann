"""Scan saved spherical sets (npy, rows = points, normalised here): diametral angle, edge count, number of directed edges
(q,p) for which the edge-plane colouring applies (gap > 90 deg) and verification of the colouring.
Usage: edge_scan.py FILES..."""
import sys, json, glob, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import nrm
from edgeplane import try_edge, check
rows = []
for f in sys.argv[1:]:
    X = np.load(f)
    if X.ndim != 2 or X.shape[1] != 4: continue
    X = nrm(X); keep = []
    for k in range(len(X)):
        if all(X[k] @ X[j] < 1 - 1e-9 for j in keep): keep.append(k)
    X = X[keep]; G = X @ X.T; np.fill_diagonal(G, 2); t = G.min()
    E = [(i, j) for i, j in zip(*np.nonzero(np.triu(G <= t + 1e-7, 1)))]
    nb = {i: [] for i in range(len(X))}
    for i, j in E: nb[i].append(j); nb[j].append(i)
    ok = bad = 0; reasons = {}
    for i, j in E:
        for q, p in ((i, j), (j, i)):
            col, why = try_edge(X, t, nb, q, p, tolB=1e-7, tolP=1e-7)
            if col is None:
                reasons[why.split()[0]] = reasons.get(why.split()[0], 0) + 1; continue
            if check(col, E): bad += 1
            else: ok += 1
    degs = [len(v) for v in nb.values()]
    rows.append({'f': f.split('/')[-1], 'n': len(X), 'theta': round(float(np.degrees(np.arccos(t))), 3), 'E': len(E),
                 'mindeg': min(degs), 'ok': ok, 'bad': bad, 'fail': reasons})
for r in sorted(rows, key=lambda r: r['theta']): print(json.dumps(r))
