"""qphi.py — plane-star capacities Q(phi) for the central regular-simplex fan cell (agent cap).

Q(phi) = P(the cell T of a uniform random point q contains a 120-degree great-circle arc through q
          whose midpoint is at angle phi from q), phi in [0, 60] degrees.
phi = 0: arcs centred at q  (= s*(120), the Sigma-sphere capture);  phi = 60: arcs starting at q (= q*(120), star).
Exact per-sample test (linear algebra on the 4x4 Gram matrix of projected facet normals); Monte Carlo over q.
Usage: uv run --no-project --with numpy python qphi.py N SEED
"""
import itertools
import sys

import numpy as np


def simplex4() -> np.ndarray:
    """Rows v_0..v_4: unit vectors in R^4 with <v_i, v_j> = -1/4 (closed form via R^5)."""
    w = np.eye(5) - np.ones((5, 5)) / 5.0
    w = w / np.linalg.norm(w, axis=1, keepdims=True)
    # orthonormal basis of the hyperplane sum x = 0 (deterministic: Helmert-type basis)
    basis = np.zeros((4, 5))
    for k in range(1, 5):
        row = np.zeros(5)
        row[:k] = 1.0
        row[k] = -float(k)
        basis[k - 1] = row / np.linalg.norm(row)
    v = w @ basis.T
    g = v @ v.T
    assert np.allclose(np.diag(g), 1.0) and np.allclose(g[~np.eye(5, dtype=bool)], -0.25)
    return v


def member(a: np.ndarray, phi_deg: float) -> np.ndarray:
    """a: (N,4) facet-normal coordinates A_j = <q, nu_j> > 0. Returns bool (N,): q in R_phi(T)."""
    n = a.shape[0]
    l1 = np.radians(60.0 + phi_deg)
    l2 = np.radians(60.0 - phi_deg)
    lo = -a / np.tan(l1)
    hi = a / np.tan(l2) if l2 > 1e-12 else np.full_like(a, 1e6)
    gnu = 0.5 * (np.eye(4) + np.ones((4, 4)))
    gq = gnu[None, :, :] - a[:, :, None] * a[:, None, :]
    tol = 1e-11
    big = np.full(n, -np.inf)
    small = np.full(n, np.inf)
    zero_in = np.all((lo <= tol) & (hi >= -tol), axis=1)
    small[zero_in] = 0.0
    for size in (1, 2, 3):
        for s in itertools.combinations(range(4), size):
            s_idx = list(s)
            gs = gq[:, s_idx][:, :, s_idx]
            det = np.linalg.det(gs)
            ok_det = np.abs(det) > 1e-14
            gs_safe = gs.copy()
            gs_safe[~ok_det] = np.eye(size)
            for sides in itertools.product((0, 1), repeat=size):
                b = np.stack([lo[:, j] if sd == 0 else hi[:, j] for j, sd in zip(s_idx, sides)], axis=1)
                c = np.linalg.solve(gs_safe, b[:, :, None])[:, :, 0]
                norm2 = np.einsum('ni,ni->n', b, c)
                vals = np.einsum('nkj,nj->nk', gq[:, :, s_idx], c)
                feas = ok_det & np.all((vals >= lo - tol) & (vals <= hi + tol), axis=1)
                small = np.where(feas, np.minimum(small, norm2), small)
                if size == 3:
                    big = np.where(feas, np.maximum(big, norm2), big)
    return (small <= 1.0) & (big >= 1.0)


def main() -> None:
    nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
    v = simplex4()
    nu = v[0][None, :] - v[1:]
    nu = nu / np.linalg.norm(nu, axis=1, keepdims=True)
    gn = nu @ nu.T
    assert np.allclose(gn, 0.5 * (np.eye(4) + np.ones((4, 4))))
    q = rng.standard_normal((nsamp, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    a = q @ nu.T
    inside = np.all(a > 0, axis=1)
    a = a[inside]
    m = a.shape[0]
    print(f"samples on S^3 {nsamp}, in cell {m} (fraction {m / nsamp:.4f}, expect 0.2)")
    # direct q*(120): reach >= 120 deg  <=>  dist(-q, T) <= 60 deg  <=> exists unit d: <d,nu_j> >= A_j/sqrt3
    for phi in (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 59.0, 60.0):
        mem = member(a, phi)
        p = mem.mean()
        se = np.sqrt(p * (1 - p) / m)
        print(f"phi {phi:5.1f}  Q = {p:.4f} +- {se:.4f}")
    sys.stdout.flush()


if __name__ == "__main__":
    main()
