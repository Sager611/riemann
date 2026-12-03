"""Hub capture by feature type above and below r_vf (agent chords4; LAYER.md §12). NUMERICAL.
Hub (star) X = {p} ∪ (S(p,1) ∩ B(0,R)), |p| = R; capture by cell 0 decided exactly (struct_exp.star_good); hub positions uniform on
S(0,R); each capturing position is labelled by the nearest cell feature direction: edge midpoint (6), vertex (4), facet centroid (4).
Usage: uv run --no-project --with numpy python vf_types.py N
"""
from __future__ import annotations

import sys

import numpy as np

from struct_exp import V, W, star_good

verts = W / np.linalg.norm(W, axis=1, keepdims=True)
edges = np.array([(W[a] + W[b]) / np.linalg.norm(W[a] + W[b]) for a in range(4) for b in range(a + 1, 4)])
facets = np.array([(V[0] - W[a]) / np.linalg.norm(V[0] - W[a]) for a in range(4)])
rvf = (4 - np.sqrt(6)) / 5


def main() -> None:
    n = int(sys.argv[1])
    rng = np.random.default_rng(21)
    print(f"r_vf = {rvf:.6f}")
    print("r        E_edge      E_facet     E_vertex    E_edge/d^2.5  E_facet/d'^2  E_vertex/d'^3   (d = r - 0.3, d' = r - r_vf)")
    for r in (0.306, 0.31, 0.3105, 0.312, 0.315, 0.318, 0.322, 0.326, 0.33, 1 / 3):
        tot = np.zeros(3)
        for _ in range(4):
            z = rng.normal(size=(n, 4))
            z /= np.linalg.norm(z, axis=1, keepdims=True)
            good = star_good(np.sqrt(r) * z, r)
            feats = np.stack([(z @ edges.T).max(axis=1), (z @ facets.T).max(axis=1), (z @ verts.T).max(axis=1)], axis=1)
            lab = feats.argmax(axis=1)
            for k in range(3):
                tot[k] += (good & (lab == k)).sum()
        E = 5 * tot / (4 * n)
        d, dp = r - 0.3, r - rvf
        f = f"{E[1] / dp ** 2:12.3f}  {E[2] / dp ** 3:12.1f}" if dp > 0 else f"{'-':>12}  {'-':>12}"
        print(f"{r:.4f}  {E[0]:.3e}  {E[1]:.3e}  {E[2]:.3e}  {E[0] / d ** 2.5:10.1f}  {f}", flush=True)


if __name__ == "__main__":
    main()
