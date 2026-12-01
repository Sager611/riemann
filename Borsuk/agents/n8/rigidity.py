#!/usr/bin/env python3
"""First-order flexibility of projector sets keeping the whole orthogonality relation diametral (agent n8, class 3).
iota: P(F^k) -> traceless Herm_k(F) (R^{N-1}), iota(z) = zz* - I/k.  Deformation phi = iota + eps*eta, eta in (polynomials of
degree <= DEG in iota) x R^{N-1}.  To first order the diametral set stays the full relation O iff
   L(z,w) = <iota z - iota w, eta z - eta w> is constant on O
(otherwise the Morse-Bott maximum of |phi z - phi w|^2 near O concentrates where L|O is maximal).
Trivial solutions: eta = M iota + b, M in so(N-1) + R*I, b constant: dim = (N-1)(N-2)/2 + 1 + (N-1).
Prints the solution-space dimension.  Usage: rigidity.py FIELD k DEG NPAIRS SEED"""
import numpy as np, sys, itertools
F, k, DEG, NP, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); cplx = F == 'C'
def rnd(m):
    z = rng.normal(size=(m, k)) + (1j * rng.normal(size=(m, k)) if cplx else 0); return z / np.linalg.norm(z, axis=1, keepdims=True)
# orthonormal basis of traceless Hermitian (or symmetric) k x k matrices
basis = []
for a in range(k - 1):
    d = np.zeros(k); d[:a + 1] = 1; d[a + 1] = -(a + 1); basis.append(np.diag(d) / np.linalg.norm(d))
for i in range(k):
    for j in range(i + 1, k):
        E = np.zeros((k, k), complex); E[i, j] = E[j, i] = 1 / np.sqrt(2); basis.append(E)
        if cplx:
            E = np.zeros((k, k), complex); E[i, j] = -1j / np.sqrt(2); E[j, i] = 1j / np.sqrt(2); basis.append(E)
Bm = np.array(basis); n = len(Bm)
def iota(z):  # coordinates of zz* - I/k
    P = np.einsum('mi,mj->mij', z, z.conj()); return np.real(np.einsum('mij,bji->mb', P, Bm))
mons = [m for dgr in range(DEG + 1) for m in itertools.combinations_with_replacement(range(n), dgr)]
def monos(X):
    out = np.ones((len(X), len(mons)))
    for c, m in enumerate(mons):
        for t in m: out[:, c] *= X[:, t]
    return out
# basis of the function space on the projective space: SVD of monomial values on a sample
S = monos(iota(rnd(4000))); U, sv, Vt = np.linalg.svd(S, full_matrices=False)
r = int(np.sum(sv > 1e-9 * sv[0])); T = Vt[:r].T / sv[:r]   # monomials -> orthonormal-ish functions
z = rnd(NP); w = rng.normal(size=(NP, k)) + (1j * rng.normal(size=(NP, k)) if cplx else 0)
w = w - np.einsum('mi,mi->m', w, z.conj())[:, None] * z; w /= np.linalg.norm(w, axis=1, keepdims=True)
Iz, Iw = iota(z), iota(w); Fz, Fw = monos(Iz) @ T, monos(Iw) @ T
A = np.einsum('mj,ma->maj', Iz - Iw, Fz - Fw).reshape(NP, r * n)
A = np.hstack([A, -np.ones((NP, 1))])
sv2 = np.linalg.svd(A, compute_uv=False)
null = int(np.sum(sv2 < 1e-8 * sv2[0])) + max(0, A.shape[1] - NP)
triv = n * (n - 1) // 2 + 1 + n
print({'field': F, 'k': k, 'deg': DEG, 'fn_dim': r, 'unknowns': A.shape[1], 'pairs': NP, 'null_dim': null, 'trivial': triv,
       'smallest_sv': [float('%.2e' % x) for x in sv2[-(null + 4):][::-1][:null + 4]]})
