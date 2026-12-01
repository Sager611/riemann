import numpy as np
D = np.load('Borsuk/certs/cp2_9part/cp2_9part.npz'); Z, R, lab = D['Z'], D['R'], D['lab']
rho = np.arctan(R / np.linalg.norm(Z, axis=1)); Zn = Z / np.linalg.norm(Z, axis=1, keepdims=True); th = 0.0
for L in range(9):
    P = np.nonzero(lab == L)[0]; G = np.arccos(np.clip(np.abs(Zn[P] @ Zn[P].conj().T), 0, 1)) + rho[P][:, None] + rho[P][None, :]
    np.fill_diagonal(G, 2 * rho[P]); th = max(th, float(G.max()))
mu0 = np.pi / 2 - th
s2 = np.sin(mu0) ** 2
# robustness radius: |K_phi - K_0| <= 4*sqrt2*eps + 4*eps^2 =: delta; need delta < sin^2(mu0)
eps = (-4 * np.sqrt(2) + np.sqrt(32 + 16 * s2)) / 8
print('N', len(Z), 'max angle sum', th, 'margin mu0 (rad)', mu0, 'sin^2 mu0', s2, 'eps0', eps)
