import sys, itertools, numpy as np
ETH = 2 ** 0.5
X_all = np.load(sys.argv[1], allow_pickle=True); NS = int(sys.argv[2])
stats = []
for si in range(NS):
    X = np.array(X_all[si], float); P = X[:3]; n = len(X)
    M = np.vstack([P[:, :2].T, np.ones(3)]); mu = np.linalg.solve(M, np.vstack([X[:, :2].T, np.ones(n)])).T
    dl = 1 / 3 - np.sum(X ** 2, 1)
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False)
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); pa = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    N = [[y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12] for k in range(3)]
    E = np.full(n, np.nan); side = {}
    for k in range(3):
        i, j = [m for m in range(3) if m != k]
        for y in N[k]: E[y] = (mu[y, i] + dl[y]) * (mu[y, j] + dl[y]) / nb[y] ** 2; side[y] = k
    for p_ in range(3):
        sh = [y for y in N[p_] if E[y] < ETH]
        if not sh: gap, st = 360.0, 0.0
        else:
            d = np.sort(pa[sh]); dd = np.r_[d, d[0] + 360]; g = np.diff(dd); i0 = int(np.argmax(g)); gap, st = g[i0], dd[i0]
        if gap <= 90: continue
        mid = st + gap / 2  # quarter centred in the gap
        inq = lambda th: abs(((th - mid + 180) % 360) - 180) < 45
        Mp = [y for y in N[p_] if inq(pa[y])]
        out = []
        for q_ in range(3):
            if q_ == p_: continue
            r_ = 3 - p_ - q_
            for y in Mp:
                for z in N[q_]:
                    if A[y, z]:
                        phi = abs(((pa[z] - pa[y] + 180) % 360) - 180)
                        rel = ((pa[z] - mid + 180) % 360) - 180
                        out.append((q_, round(float(E[y]), 2), round(float(E[z]), 2), round(float(phi)), round(float(rel)), round(float(dl[y]), 3), round(float(nb[y]), 3), round(float(mu[z, p_] + dl[z]), 2)))
        stats.append((si, p_, round(float(gap)), len(Mp), out))
for s in stats[:40]:
    print(s[:4], 'cross edges from Mp:', len(s[4]))
    for e in s[4][:12]: print('   q', e[0], 'E_y', e[1], 'E_z', e[2], 'phi', e[3], 'z-angle rel. to quarter centre', e[4], 'delta_y', e[5], '|b_y|', e[6], 'a^p_z', e[7])
