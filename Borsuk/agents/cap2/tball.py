"""E-B (agent cap2): EXACT per-rotation capture test for the translated-ball family at squared radius r.
X_c = closed ball B(c e4, 1/2) cut by the ball B(0, R), R^2 = r. Its unit chords are the antipodal pairs
x = c e4 + v, y = c e4 - v, |v| = 1/2, with both ends in B(0,R)  <=>  |v4| <= kap/2, kap = (R^2 - c^2 - 1/4)/c.
(Normal form: X' = (X_c ∩ B(-R e4, 1)) ∪ {-R e4} keeps every such chord when 2R^2 + 2Rc <= 1 + slack, see notes; it has
circumcentre 0 and circumradius R.)  Cell k (closed cone, facet normals n_j) contains such a chord iff
  (i) <e4, n_j> >= 0 for all j (c e4 in the cell; the midpoint of a chord in a convex cell lies in it), and
 (ii) the symmetric polytope P = {v : |<v,n_j>| <= c<e4,n_j>, |v4| <= kap/2} has max |v| >= 1/2
      (P convex and symmetric: it then contains a vector of norm exactly 1/2).
Max |v| over P is attained at a vertex: 4 active slab constraints out of 5, all sign patterns.
Usage: uv run --no-project --with numpy python tball.py NROT SEED r c1 c2 ...   (c values; 'opt' scans a grid)
"""
from __future__ import annotations

import itertools
import sys

import numpy as np

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B4 = U5[:, :4]
V = (E5 @ B4) / np.linalg.norm(E5 @ B4, axis=1, keepdims=True)


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


E4 = np.array([0.0, 0.0, 0.0, 1.0])
SIGNS = list(itertools.product((1.0, -1.0), repeat=4))


def maxnorm_slabs(N: np.ndarray, b: np.ndarray) -> float:
    """max |v| over {v : |<v, N_i>| <= b_i}, N: 5x4 rows, b >= 0 (bounded if N has rank 4)."""
    best = -1.0
    for drop in range(5):
        idx = [i for i in range(5) if i != drop]
        A = N[idx]
        if abs(np.linalg.det(A)) < 1e-12:
            continue
        Ainv = np.linalg.inv(A)
        for sg in SIGNS:
            v = Ainv @ (np.array(sg) * b[idx])
            if abs(N[drop] @ v) <= b[drop] + 1e-12:
                best = max(best, float(v @ v))
    return np.sqrt(best) if best >= 0 else 0.0


def e1(W: np.ndarray, c: float, kap: float) -> int:
    nb = 0
    for k in range(5):
        n = np.array([(W[k] - W[j]) / np.linalg.norm(W[k] - W[j]) for j in range(5) if j != k])
        a = n @ E4
        if np.any(a < 0):
            continue
        N = np.vstack([n, E4])
        b = np.concatenate([c * a, [kap / 2]])
        if maxnorm_slabs(N, b) >= 0.5 - 1e-12:
            nb += 1
    return nb


def main() -> None:
    nrot = int(sys.argv[1])
    seed = int(sys.argv[2])
    r = float(sys.argv[3])
    R = np.sqrt(r)
    cs = sys.argv[4:]
    if cs == ["opt"]:
        lo, hi = np.sqrt(0.05), np.sqrt(r - 0.25)
        cvals = list(np.linspace(lo, hi, 6))
    else:
        cvals = [float(x) for x in cs]
    for c in cvals:
        kap = (r - c * c - 0.25) / c
        if kap < 0:
            print(f"c = {c:.5f}: no chord inside the ball")
            continue
        rng = np.random.default_rng(seed)
        tot = 0
        anyb = 0
        for _ in range(nrot):
            Q = haar(rng)
            nb = e1(V @ Q.T, c, kap)
            tot += nb
            anyb += nb > 0
        nf = 2 * r + 2 * R * c  # |x + R e4|^2 at x4 = c (normal-form check, needs <= 1)
        print(f"r = {r:.5f}  c = {c:.5f}  kap = {kap:.5f}  E_1 = {tot/nrot:.4f}  P(some bad) = {anyb/nrot:.4f}  "
              f"normal-form chord check 2r+2Rc = {nf:.4f}", flush=True)


if __name__ == "__main__":
    main()
