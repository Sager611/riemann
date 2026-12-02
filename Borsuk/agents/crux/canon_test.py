#!/usr/bin/env python3
"""canon_test.py - (agent crux) on saved crux sets: bulge excess E of contact neighbours, shallow shadows (E < ETH) and whether TRI2
works with p = a contact whose shallow shadow misses a quarter Q_j (the provable part of Lemma X), j = that quarter.
Usage: canon_test.py ETH FILE.npy [...]"""
import sys, itertools, numpy as np
ETH = float(sys.argv[1])
def analyse(X):
    P = X[:3]; n = len(X); P2 = P[:, :2]
    M = np.vstack([P2.T, np.ones(3)])
    mu = np.linalg.solve(M, np.vstack([X[:, :2].T, np.ones(n)])).T
    dl = 1 / 3 - np.sum(X ** 2, 1)
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False)
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    N = [[y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12] for k in range(3)]
    E = np.full(n, np.nan)
    for k in range(3):
        i, j = [m for m in range(3) if m != k]
        for y in N[k]:
            ai, aj = mu[y, i] + dl[y], mu[y, j] + dl[y]
            E[y] = ai * aj / max(nb[y] ** 2, 1e-300)
    # shallow shadow gaps
    gaps = []
    for k in range(3):
        sh = [y for y in N[k] if E[y] < ETH]
        if not sh: gaps.append((360.0, 0.0)); continue
        d = np.sort(pa[sh]); dd = np.r_[d, d[0] + 360]; g = np.diff(dd); i0 = int(np.argmax(g)); gaps.append((float(g[i0]), float(dd[i0])))
    # all valid TRI2 choices
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0]))
    valid = []
    for p_, q_ in itertools.permutations(range(3), 2):
        for al in crit:
            quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
            for jp in range(4):
                Mp = [y for y in N[p_] if quarter[y] == jp]
                for jq in range(4):
                    if jq == jp: continue
                    Mq = [z for z in N[q_] if quarter[z] == jq]
                    if not any(A[y, z] for y in Mp for z in Mq): valid.append((p_, q_, al, jp, jq, len(Mp)))
    canon = []
    for (p_, q_, al, jp, jq, mp) in valid:
        g, st = gaps[p_]
        if g <= 90: continue
        lo = (al + 90 * jp) % 360
        if ((lo - st) % 360) + 90 <= g + 1e-9: canon.append((p_, q_, al, jp, jq, mp))
    ndeep = sum(1 for k in range(3) for y in N[k] if E[y] >= ETH)
    return valid, canon, gaps, ndeep, np.nanmax(E) if np.any(~np.isnan(E)) else 0
tot = dict(sets=0, anyvalid=0, shallowmiss=0, canon=0, canon_noMp=0)
for f in sys.argv[2:]:
    X = np.load(f, allow_pickle=True)
    sets = list(X) if (X.dtype == object or X.ndim == 3) else [X]
    for i, Y in enumerate(sets):
        Y = np.array(Y, float); valid, canon, gaps, ndeep, emax = analyse(Y)
        tot['sets'] += 1; tot['anyvalid'] += bool(valid); sm = any(g > 90 for g, _ in gaps); tot['shallowmiss'] += sm
        tot['canon'] += bool(canon); tot['canon_noMp'] += any(c[5] == 0 for c in canon)
        if not canon or not valid:
            print(f, i, 'n', len(Y), 'valid', len(valid), 'canon', len(canon), 'shallow gaps', [round(g) for g, _ in gaps], 'ndeep', ndeep, 'Emax', round(float(emax), 2))
print('ETH', ETH, tot)
