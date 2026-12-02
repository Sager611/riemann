"""contact_share.py - share of E[#bad cells] coming from pairs that involve a contact (open3b).  Usage: contact_share.py T files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
rng = np.random.default_rng(9); T = float(sys.argv[1])
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NR = 2000; M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
for f in sys.argv[2:]:
    X = np.load(f)[:, :4]
    C = np.vstack([np.argmax(np.einsum('pd,nkd->npk', X, DIRS[s:s+200]), 2).astype(np.int8) for s in range(0, NR, 200)])
    D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); con = (I < 3) | (J < 3)
    def E_of(mask):
        bad = np.zeros((NR, 5), bool); Ii, Jj = I[mask], J[mask]
        for s in range(0, len(Ii), 3000):
            same = C[:, Ii[s:s+3000]] == C[:, Jj[s:s+3000]]
            for k in range(5): bad[:, k] |= np.any(same & (C[:, Ii[s:s+3000]] == k), 1)
        return bad.sum(1).mean()
    deep = np.ones(NR, bool)
    for k in range(3):
        S = DIRS[:, :, :] @ (c3b.P[k] / c3b.R); deep &= np.sort(S, 1)[:, -1] >= np.cos(np.radians(44.5))   # contact within 44.5 deg of its cell centre
    print(f.split('/')[-1], 'n', len(X), 'far pairs', len(I), 'with contact', int(con.sum()), f'E all {E_of(np.ones(len(I), bool)):.3f}  E contact-pairs {E_of(con):.3f}  E other {E_of(~con):.3f}  P(all contacts deep) {deep.mean():.3f}', flush=True)

