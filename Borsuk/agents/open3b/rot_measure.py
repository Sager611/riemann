"""rot_measure.py - fraction of Haar-random CENTRAL simplex fans (apex 0) with no same-cell pair at distance >= T, on given
sets; also the single-cell union bound 5*P(cell 0 bad).  (open3b)  Usage: rot_measure.py NROT files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(0)
NROT = int(sys.argv[1])
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M)
    return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]   # Haar on O(4)
Qs = haar(NROT)
DIRS = np.einsum('kd,nED->nkE', V5, Qs.transpose(0, 2, 1)[:, None, :, :].repeat(1, 1)[:, 0][:, None]) if False else np.einsum('kd,ned->nke', V5, Qs)
# DIRS[n, k, :] = Q_n v_k  (Q_n acting on v_k): (Q v)_e = sum_d Q[e, d] v[d]
for f in sys.argv[2:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    X = X[:, :4]
    if len(X) > 2000: X = np.vstack([X[:3], X[3:][rng.choice(len(X) - 3, 2000, replace=False)]])
    D2 = c3b.dist2(X)
    out = [f.split('/')[-1], len(X)]
    for T in (0.97, 0.99, 0.999):
        E = np.argwhere(np.triu(D2 >= T * T - 1e-12, 1))
        good = 0; bad0 = 0
        CH = max(10, min(500, 3_000_000 // max(1, len(E))))
        for s in range(0, NROT, CH):
            C = np.argmax(np.einsum('nd,mkd->mnk', X, DIRS[s:s + CH]), 2).astype(np.int8)    # (m, n)
            same = C[:, E[:, 0]] == C[:, E[:, 1]]                               # (m, |E|)
            good += int(np.sum(~same.any(1)))
            bad0 += int(np.sum((same & (C[:, E[:, 0]] == 0)).any(1)))
        out += [f'T={T}: |E|={len(E)} good={good / NROT:.3f} 5P0={5 * bad0 / NROT:.3f}']
    print(*out, flush=True)


