"""rotmeasure5.py — union-bound statistics for central simplex fans (apex o, Haar-random Q in O(4)) on five-contact sets (agent low5;
NUMERICAL; open3b's UB(T) target, UB.md). For each set: E[#bad cells] (a cell is bad if it contains x, y with |x - y| >= T) and
P(no bad cell), T in {0.95, 0.97, 0.99, 0.999}. UB(T): E < 1 for every compact admissible set => some fan splits it into parts < T.
Usage: rotmeasure5.py NROT seed set1.npy [set2.npy ...]   (sets: contacts first; at most 3,000 points are used, contacts kept)"""
import sys, json, numpy as np
NROT = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
Qs = haar(NROT); DIRS = np.einsum('kd,ned->nke', V5, Qs)        # DIRS[n, k] = Q_n v_k
for f in sys.argv[3:]:
    X = np.load(f)[:, :4]
    if len(X) > 3000: X = np.vstack([X[:5], X[5:][rng.choice(len(X) - 5, 3000, replace=False)]])
    G = X @ X.T; nx = np.diag(G); D2 = nx[:, None] + nx[None] - 2 * G
    out = {'set': f.split('/')[-1], 'n': len(X), 'diam': round(float(np.sqrt(D2.max())), 6)}
    for T in (0.95, 0.97, 0.99, 0.999):
        E = np.argwhere(np.triu(D2 >= T * T - 1e-12, 1))
        if len(E) == 0: out[f'T{T}'] = {'pairs': 0, 'E_bad': 0.0, 'P_good': 1.0}; continue
        good = 0; nbad = 0; CH = max(10, min(500, 3_000_000 // max(1, len(E))))
        for s in range(0, NROT, CH):
            C = np.argmax(np.einsum('nd,mkd->mnk', X, DIRS[s:s + CH]), 2).astype(np.int8)
            ci, cj = C[:, E[:, 0]], C[:, E[:, 1]]; same = ci == cj
            good += int(np.sum(~same.any(1)))
            for k in range(5): nbad += int(np.sum((same & (ci == k)).any(1)))
        out[f'T{T}'] = {'pairs': int(len(E)), 'E_bad': round(nbad / NROT, 4), 'P_good': round(good / NROT, 4)}
    print(json.dumps(out), flush=True)
