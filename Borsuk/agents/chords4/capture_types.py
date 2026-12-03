"""How bad cells are bad on the project's exact Open4 adversaries (agent chords4; LAYER.md §12). NUMERICAL.
For sampled Haar rotations, each bad cell (some unit pair of X in one closed cell) is classified by the cone-coordinate sign vectors
sigma = sign(s - t) (ties +) of its captured unit pairs: balanced (sum sigma = 0, the Lemma-C type) or unbalanced (vertex-facet type).
Reports E_1 and the share of bad cells that are bad ONLY through unbalanced pairs (invisible to Lemma C's 15-event cover).
Usage: uv run --no-project --with numpy python capture_types.py NROT FILE...
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Fr

import numpy as np

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
V = (E5 @ U5[:, :4])
V = V / np.linalg.norm(V, axis=1, keepdims=True)
AINV = [np.linalg.inv(np.stack([-V[j] for j in range(5) if j != k], axis=1)) for k in range(5)]


def load(fn: str) -> np.ndarray:
    J = json.load(open(fn))
    if "points_float" in J:
        return np.array(J["points_float"], dtype=float)
    if "SCALE" in J:
        S = Fr(J["SCALE"])
        pts = [[float(Fr(c)) for c in p] for p in J.get("contacts", [])] + [[float(Fr(c) / S) for c in p] for p in J["points"]]
        return np.array(pts)
    return np.array([[float(Fr(c)) for c in p] for p in J["points"]])


def main() -> None:
    nrot = int(sys.argv[1])
    rng = np.random.default_rng(4242)
    Qs = []
    for _ in range(nrot):
        z = rng.normal(size=(4, 4))
        q, r = np.linalg.qr(z)
        Qs.append(q * np.sign(np.diag(r)))
    for fn in sys.argv[2:]:
        X = load(fn)
        thr = (1 - 1e-9) ** 2
        Is, Js = [], []
        for s0 in range(0, len(X), 512):
            D2 = ((X[s0:s0 + 512, None] - X[None]) ** 2).sum(-1)
            a, b = np.nonzero(D2 >= thr)
            keep = b > a + s0
            Is.append(a[keep] + s0)
            Js.append(b[keep])
        I = np.concatenate(Is)
        J = np.concatenate(Js)
        r2 = float((X * X).sum(1).max())
        bad = bal = unb_only = 0
        for Q in Qs:
            Wf = V @ Q.T
            cl = np.argmax(X @ Wf.T, 1)
            same = cl[I] == cl[J]
            for k in set(cl[I][same].tolist()):
                sel = same & (cl[I] == k)
                xs = X[I[sel]] @ Q                         # cell frame: Q^T x
                ys = X[J[sel]] @ Q
                s = xs @ AINV[k].T
                t = ys @ AINV[k].T
                sig = np.where(s - t >= 0, 1, -1).sum(1)
                bad += 1
                if (sig == 0).any():
                    bal += 1
                else:
                    unb_only += 1
        print(json.dumps({"set": fn.split("/")[-1], "R2": round(r2, 5), "unit_pairs": int(len(I)), "E1": round(bad / nrot, 4),
                          "bad_cells_with_balanced_pair": round(bal / max(bad, 1), 3),
                          "bad_cells_unbalanced_only": round(unb_only / max(bad, 1), 3)}), flush=True)


if __name__ == "__main__":
    main()
