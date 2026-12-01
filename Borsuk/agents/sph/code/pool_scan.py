"""Maximal subsets of a point pool (unit vectors, npy) with diametral angle theta (all pairwise angles <= theta), built
greedily with a bias toward many diametral pairs; then the edge-plane scan (edgeplane.try_edge) on every directed edge.
Usage: pool_scan.py POOL.npy THETA_LO THETA_HI NSUB SEED"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import nrm
from edgeplane import try_edge, check
P = nrm(np.load(sys.argv[1])); lo, hi, NS, seed = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)
G = P @ P.T; vals = np.unique(np.round(G[np.triu_indices(len(P), 1)], 9))
angs = [v for v in vals if lo <= np.degrees(np.arccos(v)) <= hi]
for t in angs:
    th = np.degrees(np.arccos(t))
    agg = {'pool': sys.argv[1].split('/')[-1], 'theta': round(float(th), 3), 'subsets': 0, 'n': [], 'E': [], 'mindeg': [], 'ok': [], 'bad': 0, 'fail': {}}
    for s in range(NS):
        ch = [int(rng.integers(len(P)))]; comp = G[ch[0]] >= t - 1e-9; comp[ch[0]] = False
        score = np.zeros(len(P))
        score += np.abs(G[ch[0]] - t) < 1e-9
        while comp.any():
            idx = np.flatnonzero(comp); sc = score[idx] + rng.random(len(idx)) * 0.5
            k = int(idx[np.argmax(sc)]) if rng.random() < 0.8 else int(rng.choice(idx))
            ch.append(k); comp &= G[k] >= t - 1e-9; comp[k] = False; score += np.abs(G[k] - t) < 1e-9
        X = P[ch]; GX = X @ X.T
        E = [(i, j) for i, j in zip(*np.nonzero(np.triu(np.abs(GX - t) < 1e-9, 1)))]
        nb = {i: [] for i in range(len(X))}
        for i, j in E: nb[i].append(j); nb[j].append(i)
        ok = 0
        for i, j in E:
            for q, p in ((i, j), (j, i)):
                col, why = try_edge(X, t, nb, q, p, tolB=1e-9, tolP=1e-9)
                if col is None: agg['fail'][why.split()[0]] = agg['fail'].get(why.split()[0], 0) + 1; continue
                if check(col, E): agg['bad'] += 1
                else: ok += 1
        agg['subsets'] += 1; agg['n'].append(len(X)); agg['E'].append(len(E)); agg['mindeg'].append(min(len(v) for v in nb.values())); agg['ok'].append(ok)
    a = agg
    print(json.dumps({'pool': a['pool'], 'theta': a['theta'], 'subsets': a['subsets'], 'n': [min(a['n']), max(a['n'])], 'E': [min(a['E']), max(a['E'])],
                      'mindeg_max': max(a['mindeg']), 'ok_min': min(a['ok']), 'ok_zero_count': sum(1 for o in a['ok'] if o == 0), 'bad': a['bad'], 'fail': a['fail']}), flush=True)
