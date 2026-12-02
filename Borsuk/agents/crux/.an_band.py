import numpy as np, sys
P = np.load('Borsuk/agents/crux/aws/beta/r0.3333_120.0_120.0_unsat_0.98.npy'); col = np.load('Borsuk/agents/crux/aws/beta/r0.3333_120.0_120.0_unsat_0.98_bandcol_0.98.npy')
print('points', len(P), 'class sizes', np.bincount(col, minlength=5).tolist())
R = np.sqrt(1/3)
for c in range(5):
    X = P[col == c]; D = np.sqrt(np.maximum(np.sum((X[:, None] - X[None]) ** 2, 2), 0))
    n = len(X); iu = np.triu_indices(n, 1); d = D[iu]
    # single-linkage clusters at threshold 0.98 (pairs < 0.98 connected)
    lab = -np.ones(n, int); k = 0
    for s in range(n):
        if lab[s] >= 0: continue
        st = [s]; lab[s] = k
        while st:
            u = st.pop(); nb = np.flatnonzero((D[u] < 0.98) & (lab < 0)); lab[nb] = k; st.extend(nb.tolist())
        k += 1
    sizes = np.bincount(lab)
    big = np.argsort(-sizes)[:4]
    desc = []
    for b in big:
        Y = X[lab == b]; a = Y[:, :2]; bb = Y[:, 2:]
        desc.append('n%d |x|%.2f-%.2f a-ang %s b-ang %s' % (len(Y), np.min(np.linalg.norm(Y, axis=1)), np.max(np.linalg.norm(Y, axis=1)),
            np.round(np.degrees(np.arctan2(a[:, 1], a[:, 0]).mean()), 0), np.round(np.degrees(np.arctan2(bb[:, 1], bb[:, 0])).mean(), 0)))
    print('class', c, 'n', n, 'maxd %.3f' % d.max(), 'pairs>1', int((d > 1).sum()), 'clusters', k, 'sizes', sorted(sizes.tolist(), reverse=True)[:6])
    for s_ in desc: print('    ', s_)
