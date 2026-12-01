#!/usr/bin/env python3
"""First-order flexibility of projector sets keeping the whole orthogonality relation diametral, modulo reparametrisation
(agent n8, class 3).  iota(z) = zz* - I/k in traceless Herm_k(F) = R^n.  eta = polynomial map of degree <= DEG in iota.
Condition: L(z,w) = <iota z - iota w, eta z - eta w> constant on O = {z perp w}.  Tangential eta (eta(z) in T_z) give L = 0 on O
(first-order maximality), so only the normal part matters.  We compute the solution space, project it to normal fields
(sampled), and compare its rank with the normal parts of the trivial solutions (so(n) iota + R iota + constants).
Usage: rigidity2.py FIELD k DEG NPAIRS SEED"""
import numpy as np, sys, itertools
F, k, DEG, NP, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); cplx = F == 'C'
def rnd(m):
    z = rng.normal(size=(m, k)) + (1j * rng.normal(size=(m, k)) if cplx else 0); return z / np.linalg.norm(z, axis=1, keepdims=True)
basis = []
for a in range(k - 1):
    d = np.zeros(k); d[:a + 1] = 1; d[a + 1] = -(a + 1); basis.append(np.diag(d).astype(complex) / np.linalg.norm(d))
for i in range(k):
    for j in range(i + 1, k):
        E = np.zeros((k, k), complex); E[i, j] = E[j, i] = 1 / np.sqrt(2); basis.append(E)
        if cplx:
            E = np.zeros((k, k), complex); E[i, j] = -1j / np.sqrt(2); E[j, i] = 1j / np.sqrt(2); basis.append(E)
Bm = np.array(basis); n = len(Bm)
def coords(H): return np.real(np.einsum('...ij,bji->...b', H, Bm))
def iota(z): return coords(np.einsum('mi,mj->mij', z, z.conj()))
mons = [m for dgr in range(DEG + 1) for m in itertools.combinations_with_replacement(range(n), dgr)]
def monos(X):
    out = np.ones((len(X), len(mons)))
    for c, m in enumerate(mons):
        for t in m: out[:, c] *= X[:, t]
    return out
S = monos(iota(rnd(4000))); U, sv, Vt = np.linalg.svd(S, full_matrices=False)
r = int(np.sum(sv > 1e-9 * sv[0])); T = Vt[:r].T / sv[:r]
z = rnd(NP); w = rng.normal(size=(NP, k)) + (1j * rng.normal(size=(NP, k)) if cplx else 0)
w = w - np.einsum('mi,mi->m', w, z.conj())[:, None] * z; w /= np.linalg.norm(w, axis=1, keepdims=True)
Iz, Iw = iota(z), iota(w); Fz, Fw = monos(Iz) @ T, monos(Iw) @ T
A = np.hstack([np.einsum('mj,ma->maj', Iz - Iw, Fz - Fw).reshape(NP, r * n), -np.ones((NP, 1))])
assert A.shape[0] >= A.shape[1]
G_ = A.T @ A; del A
ev, V_ = np.linalg.eigh(G_); sv2 = np.sqrt(np.clip(ev[::-1], 0, None))
nul = V_[:, ev < 1e-16 * ev[-1]].T   # rows: solutions (coeffs, c0); A^T A eigenvalues = squared singular values
# sample points and normal projectors
m = 150; zs = rnd(m); Is = iota(zs); Fs = monos(Is) @ T
def tangent_basis(zz):
    vs = []
    for e in np.eye(k):
        for ph in ([1, 1j] if cplx else [1]):
            xi = ph * e - np.vdot(zz, ph * e) * zz
            vs.append(coords(np.outer(zz, xi.conj()) + np.outer(xi, zz.conj())))
    Q, R_ = np.linalg.qr(np.array(vs).T); dg = np.abs(np.diag(R_)); return Q[:, dg > 1e-9]
PN = []
for zz in zs:
    Qt = tangent_basis(zz); PN.append(np.eye(n) - Qt @ Qt.T)
PN = np.array(PN)
def normal_field(eta_vals):  # eta_vals: (m, n)
    return np.einsum('mab,mb->ma', PN, eta_vals).ravel()
sol_fields = np.array([normal_field(np.einsum('ma,aj->mj', Fs, v[:-1].reshape(r, n))) for v in nul])
triv = []
for i in range(n):
    for j in range(i + 1, n):
        M = np.zeros((n, n)); M[i, j] = 1; M[j, i] = -1; triv.append(normal_field(Is @ M.T))
triv.append(normal_field(Is))
for i in range(n): triv.append(normal_field(np.tile(np.eye(n)[i], (m, 1))))
triv = np.array(triv)
def rank(Mx): s = np.linalg.svd(Mx, compute_uv=False); return int(np.sum(s > 1e-8 * s[0])) if len(s) else 0
rs, rt = rank(sol_fields), rank(triv); rboth = rank(np.vstack([sol_fields, triv]))
print({'field': F, 'k': k, 'deg': DEG, 'fn_dim': r, 'solutions': len(nul), 'normal_rank_solutions': rs, 'normal_rank_trivial': rt,
       'rank_union': rboth, 'nontrivial_normal_flexes': rs - rt if rboth == rs else 'trivial not contained!'})
