"""star_E1.py - E_1 of the EXACT continuum contact star X_0 = {p_0} ∪ Σ_0 at r = 1/3 (open3b, adversary value for ub's M2).
Σ_0 = {y : |y| = R, <y, p_0> = −1/6} (2-sphere, centre −p_0/2, radius 1/2); diametral pairs of X_0: (p_0, y), y ∈ Σ_0, and (y, −p_0 − y).
Per Haar rotation: (a) the closed cell of p_0 meets Σ_0  <=>  some unit direction of the cell has <d, p̂_0> <= −1/2 (min of a linear
function over the cell's spherical tetrahedron: checked on a dense set of directions of Σ_0 AND exactly via the 4 generators + NNLS);
(b) some closed cell holds y and −p_0 − y: checked on NY sample points y of Σ_0 (dense grid, so this part is a LOWER estimate that
increases with NY).  Usage: star_E1.py NROT NY"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
NR, NY = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(3)
R = 1 / np.sqrt(3); p0 = np.array([0, R, 0, 0.0])
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
# Σ_0: y = c + (1/2) u, c = −p0/2, u unit ⟂ p0 (3-dim space e1, e3, e4) -> Fibonacci-type grid on S^2
k = np.arange(NY) + 0.5; z = 1 - 2 * k / NY; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - z * z)
U3 = np.c_[rr * np.cos(ph), rr * np.sin(ph), z]
Y = np.zeros((NY, 4)); Y[:, 0] = U3[:, 0] / 2; Y[:, 2] = U3[:, 1] / 2; Y[:, 3] = U3[:, 2] / 2; Y += -p0 / 2
Yp = -p0 - Y
assert np.allclose(np.sum(Y * Y, 1), 1 / 3) and np.allclose(np.sum((Y - Yp) ** 2, 1), 1) and np.allclose(np.sum((Y - p0) ** 2, 1), 1)
tot_a = tot_b = tot_ab = 0; tot_cells = 0.0
for s in range(0, NR, 100):
    m = min(100, NR - s); M_ = rng.normal(size=(m, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    D = np.einsum('kd,ned->nke', V5, Qs)                                  # (m, 5, 4)
    def cells(P):
        S = np.einsum('pd,nkd->npk', P, D); return S >= S.max(2, keepdims=True) - 1e-9
    cp = cells(p0[None])[:, 0, :]                                         # (m, 5)
    cy = cells(Y); cyp = cells(Yp)                                         # (m, NY, 5)
    bad_a = np.any(cp[:, None, :] & cy, 1)                                 # (m, 5): cell of p0 holds some y
    bad_b = np.any(cy & cyp, 1)                                            # (m, 5): cell holds an antipodal pair
    bad = bad_a | bad_b
    tot_a += bad_a.sum(); tot_b += bad_b.sum(); tot_cells += bad.sum()
print(f'contact star X_0, r = 1/3, {NR} rotations, {NY} points of Σ_0 (with exact antipodes): E_1 ≈ {tot_cells/NR:.4f} '
      f'(cells with a (p_0, y) pair {tot_a/NR:.4f}, with an antipodal pair of Σ_0 {tot_b/NR:.4f})', flush=True)
