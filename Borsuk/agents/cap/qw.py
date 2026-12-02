"""qw.py — capture probability of PARTIAL plane-stars (agent cap).

Plane-star at focal point q, offset phi, direction set W (subset of the unit 2-sphere of T_q S^3):
  s_w = cos(60-phi) q + sin(60-phi) w,   t_w = cos(60+phi) q - sin(60+phi) w      (angle(s_w,t_w) = 120 deg).
Admissible (all pairwise angles <= 120) iff diam(W) <= D(phi) = arccos(-(1/2+cos^2(60+phi))/sin^2(60+phi)) (derivation: SPHERICAL.md).
Capture of the family by the cell T(q) containing q  <=>  exists w in W with  -A_j cot(60-phi) <= <w,nu_j> <= A_j cot(60+phi) (all j).
Here W = cap of angular radius rw around a uniformly random w0.  Monte Carlo over q uniform in the cell T_0.
Usage: uv run --no-project --with numpy python qw.py N SEED
"""
import itertools
import sys

import numpy as np

from qphi import simplex4


def tangent_basis(q: np.ndarray) -> np.ndarray:
    """(N,3,4): orthonormal basis of q^perp for each unit q (Householder)."""
    n = q.shape[0]
    e = np.zeros((n, 4))
    e[:, 3] = 1.0
    sgn = np.where(q[:, 3] >= 0, 1.0, -1.0)
    v = q + sgn[:, None] * e
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    h = np.eye(4)[None, :, :] - 2.0 * v[:, :, None] * v[:, None, :]
    # columns of h: h q = -sgn e_3 ; the other three columns span q^perp
    return np.transpose(h[:, :, :3], (0, 2, 1))


def polytope_meets_sphere(gv: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """gv (N,m,3) constraint vectors, lo/hi (N,m). True iff {d: lo<=<d,g_i><=hi} contains a unit vector (bounded case)."""
    n, m, _ = gv.shape
    tol = 1e-11
    big = np.full(n, -np.inf)
    small = np.full(n, np.inf)
    zero_in = np.all((lo <= tol) & (hi >= -tol), axis=1)
    small[zero_in] = 0.0
    for size in (1, 2, 3):
        for s in itertools.combinations(range(m), size):
            s_idx = list(s)
            gs = gv[:, s_idx, :]                                  # (N,size,3)
            gram = np.einsum('nik,njk->nij', gs, gs)
            det = np.linalg.det(gram)
            ok = np.abs(det) > 1e-13
            gram_safe = gram.copy()
            gram_safe[~ok] = np.eye(size)
            for sides in itertools.product((0, 1), repeat=size):
                b = np.stack([lo[:, j] if sd == 0 else hi[:, j] for j, sd in zip(s_idx, sides)], axis=1)
                finite = np.all(np.isfinite(b), axis=1)
                b_safe = np.where(np.isfinite(b), b, 0.0)
                c = np.linalg.solve(gram_safe, b_safe[:, :, None])[:, :, 0]
                d = np.einsum('ni,nik->nk', c, gs)
                norm2 = np.einsum('nk,nk->n', d, d)
                vals = np.einsum('nmk,nk->nm', gv, d)
                feas = ok & finite & np.all((vals >= lo - tol) & (vals <= hi + tol), axis=1)
                small = np.where(feas, np.minimum(small, norm2), small)
                if size == 3:
                    big = np.where(feas, np.maximum(big, norm2), big)
    return (small <= 1.0) & (big >= 1.0)


def dphi(phi: float) -> float:
    a = np.radians(60.0 + phi)
    c = -(0.5 + np.cos(a) ** 2) / np.sin(a) ** 2
    return float(np.degrees(np.arccos(max(-1.0, c))))


def main() -> None:
    nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
    v = simplex4()
    nu = v[0][None, :] - v[1:]
    nu /= np.linalg.norm(nu, axis=1, keepdims=True)
    q = rng.standard_normal((nsamp, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    a = q @ nu.T
    keep = np.all(a > 0, axis=1)
    q, a = q[keep], a[keep]
    n = q.shape[0]
    basis = tangent_basis(q)                                   # (n,3,4)
    assert np.allclose(np.einsum('nik,nk->ni', basis, q), 0.0, atol=1e-12)
    nuq = np.einsum('jk,nik->nji', nu, basis)                  # (n,4,3) coords of projected nu_j
    w0 = rng.standard_normal((n, 3))
    w0 /= np.linalg.norm(w0, axis=1, keepdims=True)
    print(f"cell samples {n}")
    for phi in (0.0, 10.0, 20.0, 30.0, 40.0, 50.0):
        dmax = dphi(phi)
        for rw in sorted({dmax / 2.0, 180.0}):
            cs, ct = 1.0 / np.tan(np.radians(60.0 - phi)), 1.0 / np.tan(np.radians(60.0 + phi))
            lo_nu = -a * cs
            hi_nu = a * ct
            if rw < 179.0:
                gv = np.concatenate([nuq, w0[:, None, :]], axis=1)
                lo = np.concatenate([lo_nu, np.full((n, 1), np.cos(np.radians(rw)))], axis=1)
                hi = np.concatenate([hi_nu, np.full((n, 1), np.inf)], axis=1)
                # replace inf by a large bound so the polytope stays bounded (the nu-slabs already bound it)
                hi = np.where(np.isfinite(hi), hi, 2.0)
            else:
                gv, lo, hi = nuq, lo_nu, hi_nu
            mem = polytope_meets_sphere(gv, lo, hi)
            p = mem.mean()
            se = np.sqrt(p * (1 - p) / n)
            print(f"phi {phi:4.1f}  D(phi) {dmax:6.2f}  W = cap radius {rw:6.2f}:  capture {p:.4f} +- {se:.4f}")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
