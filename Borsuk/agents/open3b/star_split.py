"""star_split.py - contributions to E[#bad cells] for the contact star X = contacts + Sigma_0 (open3b): (a) pairs (p_0, y), y in Sigma_0;
(b) near-antipodal pairs inside Sigma_0; (c) all.  Haar sample, closed-cell argmax (ties negligible)."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(5); R = c3b.R; P = c3b.P
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
X = np.load('Borsuk/agents/open3b/out/star0.npy'); n = len(X)
NR = 2000; M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
C = np.vstack([np.argmax(np.einsum('pd,nkd->npk', X, DIRS[s:s+200]), 2).astype(np.int8) for s in range(0, NR, 200)])      # (NR, n)
D2 = c3b.dist2(X)
for T in (0.99, 0.999, 1.0 - 1e-9):
    far = D2 >= T * T - 1e-12; np.fill_diagonal(far, False)
    I, J = np.nonzero(np.triu(far, 1))
    srcA = (I == 0) | (J == 0)                # pairs with p_0 (index 0)
    def E_of(mask):
        bad = np.zeros((NR, 5), bool); Ii, Jj = I[mask], J[mask]
        for s in range(0, len(Ii), 2000):
            same = C[:, Ii[s:s+2000]] == C[:, Jj[s:s+2000]]
            for k in range(5): bad[:, k] |= np.any(same & (C[:, Ii[s:s+2000]] == k), 1)
        return bad.sum(1).mean()
    print(f'T={T:.6f}: far pairs {len(I)} (with p_0: {srcA.sum()}); E all {E_of(np.ones(len(I), bool)):.3f}  E(p_0 pairs) {E_of(srcA):.3f}  E(inside Sigma_0) {E_of(~srcA):.3f}', flush=True)


