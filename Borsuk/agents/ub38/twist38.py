#!/usr/bin/env python3
"""twist38.py (agent ub38): union bound for the contact-adapted family F_n: central regular simplex fans with v_0 = eps*n
(n = unit normal of the hyperplane H spanned by the four contacts, eps = +-1 with prob 1/2) and Haar twist g in O(3) acting on H.
E_n(X) = average #bad cells (cell contains an exact unit pair). Compared with Haar E_1 on the same sets.
Usage: twist38.py NH FILE... (crux3 / low5 exact JSON with 4 contacts; or .npy from onesided38b with column 5 = owner)"""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import load, haar, cells, V5
def frame_fans(n, NH, rng):
    # orthonormal basis (e1,e2,e3) of n-perp; regular tetrahedron t_a in it; fans: v0 = eps n, va = -eps n/4 + sqrt15/4 g t_a
    B = np.linalg.svd(np.eye(4) - np.outer(n, n))[0][:, :3]
    T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
    M = rng.normal(size=(NH, 3, 3)); Q, Rr = np.linalg.qr(M); G = Q * np.sign(np.diagonal(Rr, axis1=1, axis2=2))[:, None, :]
    eps = np.where(rng.random(NH) < 0.5, 1.0, -1.0)
    GT = np.einsum('nij,aj->nai', G, T)  # (NH,4,3)
    va = -eps[:, None, None] * n[None, None] / 4 + np.sqrt(15) / 4 * np.einsum('nai,di->nad', GT, B)
    v0 = (eps[:, None] * n[None])[:, None]
    return np.concatenate([v0, va], 1)  # (NH,5,4)
def bad_count(X, I, J, A):
    CL = np.argmax(np.einsum('pd,nkd->npk', X, A), 2); same = CL[:, I] == CL[:, J]
    return np.stack([(same & (CL[:, J] == k)).any(1) for k in range(5)], 1)
if __name__ == '__main__':
    NH = int(sys.argv[1]); rng = np.random.default_rng(99)
    for fn in sys.argv[2:]:
        if fn.endswith('.npy'):
            Z = np.load(fn); X = Z[:, :4]; own = Z[:, 4]; nc = int((own < 0).sum()); I = own[nc:].astype(int); J = np.arange(nc, len(X)); P = X[:nc]
        else:
            X, r, nc, U = load(fn); P = X[:nc]; I = np.array([u[0] for u in U]); J = np.array([u[1] for u in U])
        if nc != 4: print(fn, 'skip: nc =', nc); continue
        n = np.linalg.svd(P)[2][-1]; assert np.allclose(P @ n, 0, atol=1e-9)
        Eh = 0.0; En = 0.0; gh = 0; gn = 0
        for s in range(0, NH, 1000):
            m = min(1000, NH - s)
            A = frame_fans(n, m, rng); b = bad_count(X, I, J, A); En += b.sum(); gn += (~b.any(1)).sum()
            Qs = haar(m, rng); A2 = np.einsum('kd,ned->nke', V5, Qs); b2 = bad_count(X, I, J, A2); Eh += b2.sum(); gh += (~b2.any(1)).sum()
        zs = X[:, :] @ n
        print('%s: Haar E_1 %.4f (P_good %.3f) | twist family E_n %.4f (P_good %.3f) | z range of points [%.3f, %.3f]' % (
            fn.split('/')[-1], Eh / NH, gh / NH, En / NH, gn / NH, zs.min(), zs.max()))

