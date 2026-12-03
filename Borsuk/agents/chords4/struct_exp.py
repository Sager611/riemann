"""Scaling exponents of E_1 for the two extreme sheet types (agent chords4). NUMERICAL (Monte Carlo in a 3-dim variable).

Both test sets are rotation-invariant about one point, so capture by cell 0 depends on one point of S^3 only:
- Sigma-sphere  X = B(c, 1/2) ∩ B(0,R), |c|^2 = 1/20 + kappa*delta: cell 0 of QF captures iff c' = Q^{-1}c lies in
  Good_S = {c' : exists unit v, |<c',v>| <= band, c' ± v/2 in C_0}, band = R^2 - 1/4 - |c|^2 (vertex enumeration, exact LP geometry);
- star          X = {p} ∪ (S(p,1) ∩ B(0,R)), |p| = R: cell 0 captures iff p' = Q^{-1}p in C_0 and
  min_{y in C_0 ∩ S(0,R)} <y, p'> <= R^2 - 1/2 (exact: minimum of a linear form over a spherical polyhedral cone, face enumeration).
E_1 = 5 P(c' in Good) with c'/|c| (resp. p'/R) uniform on S^3; estimated by sampling a cap around the cell-0 points where Good lives.
Prediction (LAYER.md §9): Sigma ~ delta^2, star ~ delta^(5/2) (a hub's position must hit a codimension-2 arc of length ~sqrt(delta)).
Usage: uv run --no-project --with numpy python struct_exp.py N
"""
from __future__ import annotations

import itertools
import sys

import numpy as np

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
V = (E5 @ U5[:, :4])
V = V / np.linalg.norm(V, axis=1, keepdims=True)
W = np.stack([-V[j] for j in range(1, 5)])                 # rays w_a of C_0 (rows)
NN = np.stack([V[0] - V[j] for j in range(1, 5)])          # inward facet normals of C_0
S0 = np.sqrt(1 / 20)


def cap_sample(center: np.ndarray, theta_m: float, n: int, rng: np.random.Generator) -> tuple[np.ndarray, float]:
    """n uniform points of the spherical cap B(center, theta_m) in S^3 and the cap's volume fraction of S^3."""
    grid = np.linspace(0, theta_m, 20001)
    cdf = np.cumsum(np.sin(grid) ** 2)
    cdf /= cdf[-1]
    th = np.interp(rng.random(n), cdf, grid)
    xi = rng.normal(size=(n, 4))
    xi -= np.outer(xi @ center, center)
    xi /= np.linalg.norm(xi, axis=1, keepdims=True)
    pts = np.cos(th)[:, None] * center[None, :] + np.sin(th)[:, None] * xi
    frac = (2 * theta_m - np.sin(2 * theta_m)) / (2 * np.pi)
    return pts, frac


def sigma_good(cp: np.ndarray, band: float) -> np.ndarray:
    """cp: (n,4) centres in the cell frame. Exact test: max |v| over the symmetric polytope >= 1."""
    n = cp.shape[0]
    b4 = 2 * cp @ NN.T                                      # (n,4)
    ok = b4.min(axis=1) >= 0
    best = np.full(n, -1.0)
    # vertices with all four facet constraints tight
    Minv = np.linalg.inv(NN)
    for signs in itertools.product([1.0, -1.0], repeat=4):
        v = (np.array(signs)[None, :] * b4) @ Minv.T
        feas = np.abs(np.sum(v * cp, axis=1)) <= band + 1e-15
        nv = np.linalg.norm(v, axis=1)
        best = np.where(feas & (nv > best), nv, best)
    # vertices with the band constraint and three facet constraints tight
    for drop in range(4):
        idx = [j for j in range(4) if j != drop]
        M = np.concatenate([np.broadcast_to(NN[idx], (n, 3, 4)), cp[:, None, :]], axis=1)   # (n,4,4)
        for signs in itertools.product([1.0, -1.0], repeat=4):
            rhs = np.concatenate([np.array(signs[:3])[None, :] * b4[:, idx], signs[3] * np.full((n, 1), band)], axis=1)
            v = np.linalg.solve(M, rhs[..., None])[..., 0]
            feas = np.abs(v @ NN[drop]) <= b4[:, drop] + 1e-15
            nv = np.linalg.norm(v, axis=1)
            best = np.where(feas & (nv > best), nv, best)
    return ok & (best >= 1.0)


FACES = [list(s) for k in range(1, 5) for s in itertools.combinations(range(4), k)]


def star_good(pp: np.ndarray, R2: float) -> np.ndarray:
    """pp: (n,4) hub positions on S(0,R) in the cell frame."""
    R = np.sqrt(R2)
    inside = (pp @ NN.T).min(axis=1) >= 0
    best = np.full(pp.shape[0], np.inf)
    for F in FACES:
        B = W[F].T                                          # (4,k) generators
        G = B.T @ B
        coef = -(pp @ B) @ np.linalg.inv(G).T               # projection of -p onto span(F), coefficients
        proj = coef @ B.T
        nrm = np.linalg.norm(proj, axis=1)
        valid = (coef > 0).all(axis=1) & (nrm > 1e-15)
        y = R * proj / np.where(nrm > 0, nrm, 1)[:, None]
        val = np.sum(y * pp, axis=1)
        best = np.where(valid & (val < best), val, best)
    return inside & (best <= R2 - 0.5)


def main() -> None:
    n = int(sys.argv[1])
    rng = np.random.default_rng(3)
    print("delta     E1(Sigma, |c|^2=1/20+delta/2)   E1/delta^2   |  E1(star)   E1/delta^2   E1/delta^2.5")
    for delta in (0.001, 0.002, 0.004, 0.008, 0.016):
        R2 = 0.3 + delta
        c2 = 0.05 + delta / 2
        band = R2 - 0.25 - c2
        th = 4.0 * np.sqrt(delta) / S0                      # cap radius around the rigid midpoint direction v_0
        pts, frac = cap_sample(V[0], min(th, 1.2), n, rng)
        good = sigma_good(np.sqrt(c2) * pts, band)
        Es = 5 * frac * good.mean()
        # star: Good lives near the 6 edge midpoints of cell 0 (rigid endpoints), at angle <= th2 around each
        Est = 0.0
        th2 = min(6.0 * np.sqrt(delta), 1.0)
        for a, b in itertools.combinations(range(4), 2):
            e = W[a] + W[b]
            e /= np.linalg.norm(e)
            pts2, frac2 = cap_sample(e, th2, n // 6, rng)
            Est += frac2 * star_good(np.sqrt(R2) * pts2, R2).mean()
        Est *= 5
        print(f"{delta:.4f}   {Es:.6e}   {Es / delta ** 2:9.2f}   |  {Est:.6e}   {Est / delta ** 2:9.2f}   {Est / delta ** 2.5:9.2f}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
