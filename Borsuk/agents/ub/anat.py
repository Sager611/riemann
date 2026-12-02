"""Anatomy of an adversarial set for UB (agent ub): which chords are captured, how often, and what structure carries E.
Usage: uv run --no-project --with numpy python anat.py SET.npy [T] [NROT]
Assumes the fan apex at the origin (sets stored centred). Prints radii/angle stats of captured pairs, hub structure, and
E split into: both endpoints on sphere (|x| >= R - 1e-3), one interior, both interior.
"""
from __future__ import annotations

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


def main() -> None:
    X = np.load(sys.argv[1])
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 0.999
    nrot = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
    if X.ndim != 2 or X.shape[1] != 4:
        raise SystemExit(f"bad shape {X.shape}")
    n = len(X)
    rad = np.linalg.norm(X, axis=1)
    D = np.sqrt(np.maximum(0, np.sum((X[:, None] - X[None]) ** 2, -1)))
    R = rad.max()
    print(f"n={n}  max radius R={R:.6f} (r={R*R:.6f})  diam={D.max():.9f}")
    I, J = np.where(np.triu(D >= T, 1))
    print(f"far pairs (>= {T}): {len(I)}")
    cosang = np.sum(X[I] * X[J], 1) / (rad[I] * rad[J])
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    cap = ang <= np.degrees(np.arccos(-2 / 3)) + 1e-9
    print(f"capturable by angle (<= 131.81 deg): {cap.sum()}  angle range [{ang.min():.2f}, {ang.max():.2f}]")
    I, J, ang = I[cap], J[cap], ang[cap]
    sph = R - 2e-3
    typ = (rad[I] >= sph).astype(int) + (rad[J] >= sph).astype(int)  # 2 = both on sphere
    rng = np.random.default_rng(11)
    tot = 0.0
    by = np.zeros(3)
    hubcount = np.zeros(n)
    for _ in range(nrot):
        Q = haar(rng)
        W = V @ Q.T
        k = np.argmax(X @ W.T, 1)
        same = k[I] == k[J]
        cells = set(k[I[same]].tolist())
        tot += len(cells)
        for t in range(3):
            cs = set(k[I[same & (typ == t)]].tolist())
            by[t] += len(cs)
        np.add.at(hubcount, I[same], 1)
        np.add.at(hubcount, J[same], 1)
    print(f"E_T estimate {tot/nrot:.4f}; cells with a captured pair of type both-sphere {by[2]/nrot:.4f}, "
          f"one-interior {by[1]/nrot:.4f}, both-interior {by[0]/nrot:.4f}")
    deg = np.bincount(np.concatenate([I, J]), minlength=n)
    top = np.argsort(-deg)[:10]
    print("top hubs (index, degree, radius, capture-hits):")
    for t in top:
        print(f"  {t:5d} {deg[t]:5d} {rad[t]:.5f} {int(hubcount[t])}")
    m = (X[I] + X[J]) / 2
    mn = np.linalg.norm(m, axis=1)
    print(f"capturable chord midpoints |m| in [{mn.min():.4f}, {mn.max():.4f}]; radii of endpoints: "
          f"min {min(rad[I].min(), rad[J].min()):.4f}")
    print(f"radius histogram of points in capturable pairs: "
          f"{np.histogram(np.concatenate([rad[I], rad[J]]), bins=[0.5,0.52,0.54,0.56,0.57,0.575,0.578])[0].tolist()}")


if __name__ == "__main__":
    main()
