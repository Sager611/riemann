
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, STEP = 0.999, 0.22, 6.0
f = sys.argv[1]; RHO0 = float(sys.argv[2])
X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
farc = adj[:, ci]; nc = np.ones(n, bool); nc[ci] = False
dcon = np.sqrt(np.maximum(((X[:, None] - Pc[None]) ** 2).sum(-1), 0))
grp = np.full(n, -1)
for k in range(3):
    o = [m for m in range(3) if m != k]; grp[nc & farc[:, o[0]] & farc[:, o[1]]] = k
ball = nc & (grp < 0) & (dcon.min(1) <= RHO0); grp[ball] = np.argmin(dcon, 1)[ball]
att = np.stack([(farc[:, k] | adj[:, grp == k].any(1)) for k in range(3)], 1)
oth = nc & (grp < 0)
MAPS = [m for m in itertools.product(range(5), repeat=3) if len(set(m)) == 3 and sum(c == 4 for c in m) <= 1]
res = []
for phi in np.arange(0, 90, STEP):
    q = (((ba - phi) % 360) // 90).astype(int)
    for MAP in MAPS:
        col = np.where(oth, q, 4)
        for k in range(3): col[ci[k]] = MAP[k]; col[grp == k] = MAP[k]
        for k in range(3):
            if MAP[k] < 4: col[oth & att[:, k] & (q == MAP[k])] = 4
        bad = np.flatnonzero(col[E[:, 0]] == col[E[:, 1]]); res.append((len(bad), phi, MAP, col, bad))
res.sort(key=lambda t: t[0]); nb, phi, MAP, col, bad = res[0]
print(f'rho0 {RHO0}: best bad {nb} at phi {phi}, map {MAP}; group sizes {[int((grp == k).sum()) for k in range(3)]}; T-far counts per contact {farc.sum(0).tolist()}')
def kind(i):
    if i in ci: return f'contact{ci.index(i)} col{col[i]}'
    t = 'grp%d' % grp[i] if grp[i] >= 0 else ('near' if bn[i] < BETA else 'far')
    return f'{t} col{col[i]} |b| {bn[i]:.3f} ang {ba[i]:.1f} dcon {np.round(dcon[i], 3).tolist()}'
from collections import Counter
cnt = Counter()
for e in bad:
    i, j = E[e]; cnt[tuple(sorted([kind(i).split()[0], kind(j).split()[0]]))] += 1
print('bad edge types:', dict(cnt))
for e in bad[:6]:
    i, j = E[e]; print('  ', round(float(np.linalg.norm(X[i] - X[j])), 5), '|', kind(i), '||', kind(j))
