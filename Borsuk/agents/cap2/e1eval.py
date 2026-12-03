"""Quick E_1 evaluator (agent cap2): exact unit pairs (|x-y| >= 1 - tol) of a set file, central fan at 0, Haar rotations.
Reads crux3/pgood.py formats (points / points_float / SCALE+contacts). Chunked (memory-safe).
Usage: uv run --no-project --with numpy python e1eval.py NROT FILE...
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Fr

import numpy as np

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B4 = U5[:, :4]
V = (E5 @ B4) / np.linalg.norm(E5 @ B4, axis=1, keepdims=True)


def load(fn: str) -> tuple[np.ndarray, bool]:
    J = json.load(open(fn))
    if "points_float" in J:
        return np.array(J["points_float"], dtype=float), True
    if "SCALE" in J:
        S = Fr(J["SCALE"])
        pts = [[float(Fr(c)) for c in p] for p in J.get("contacts", [])] + [[float(Fr(c) / S) for c in p] for p in J["points"]]
        return np.array(pts), True
    return np.array([[float(Fr(c)) for c in p] for p in J["points"]]), False


def main() -> None:
    nrot = int(sys.argv[1])
    rng = np.random.default_rng(777)
    Qs = []
    for _ in range(nrot):
        z = rng.normal(size=(4, 4))
        q, r = np.linalg.qr(z)
        Qs.append(q * np.sign(np.diag(r)))
    for fn in sys.argv[2:]:
        X, fl = load(fn)
        tol = 1e-9 if fl else 1e-12
        Is, Js = [], []
        thr = (1 - tol) ** 2
        for s0 in range(0, len(X), 512):
            D2 = ((X[s0:s0 + 512, None] - X[None]) ** 2).sum(-1)
            a, b = np.nonzero(D2 >= thr)
            keep = b > a + s0
            Is.append(a[keep] + s0)
            Js.append(b[keep])
        I = np.concatenate(Is) if Is else np.zeros(0, int)
        J = np.concatenate(Js) if Js else np.zeros(0, int)
        r2 = float((X * X).sum(1).max())
        tot = 0
        anyb = 0
        for Q in Qs:
            W = V @ Q.T
            cl = np.argmax(X @ W.T, 1)
            same = cl[I] == cl[J]
            ks = set(cl[I][same].tolist())
            tot += len(ks)
            anyb += len(ks) > 0
        d = r2 - 0.3
        print(json.dumps({"set": fn.split("/")[-1], "n": len(X), "R2": round(r2, 5), "unit_pairs": int(len(I)),
                          "E1": round(tot / nrot, 4), "P_some_bad": round(anyb / nrot, 4),
                          "E1_over_delta2": round(tot / nrot / d ** 2, 1) if d > 0 else None}), flush=True)


if __name__ == "__main__":
    main()
