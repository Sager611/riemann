"""Reversal-closed Lemma-M barrier family (agent cap2): the even "polar" field.
m(u) = c h(t) (-sin t, cos t w) for u = (cos t, sin t w) in S^3 (quaternion coordinates (real, imag)), t in [0, pi], w in S^2,
c = sqrt(r - 1/4), h(t) = min(1, t/t0, (pi - t)/t0).  m(-u) = m(u) (even), <m(u), u> = 0, |m| = c h <= c.
Chords x = m + u/2, y = m - u/2: |x - y| = 1, |x|^2 = |y|^2 = c^2 h^2 + 1/4 <= r.  As UNORDERED chords the family is reversal-
closed (index -u gives the reversed chord).  Lemma M for every pair and every orientation holds iff the geodesic Lipschitz
constant L = c * max(sqrt(1 + t0^2)/t0, cot t0, 1) is <= sin(pi/4)/(pi/2) = 0.4502 (see BARRIER2.md); t0 is chosen minimal.
E_1 estimate: Haar rotations; per rotation and cell, maximise the capture margin over u (dense sample + Nelder-Mead refine).
Usage: uv run --no-project --with numpy --with scipy python polar_E.py NROT NSAMP SEED r1 r2 ...
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.optimize import minimize

V = np.zeros((5, 4))
V[0, 0] = 1.0
EPS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
for k in range(4):
    V[k + 1] = [-0.25, *(np.sqrt(5) / 4 * np.array(EPS[k]))]


def t0_for(c: float) -> float:
    lo, hi = 0.05, 1.5
    for _ in range(60):
        mid = (lo + hi) / 2
        L = c * max(np.sqrt(1 + mid * mid) / mid, 1 / np.tan(mid), 1.0)
        if L <= 0.4502:
            hi = mid
        else:
            lo = mid
    return hi


def chords(U: np.ndarray, c: float, t0: float) -> tuple[np.ndarray, np.ndarray]:
    a = np.clip(U[:, 0], -1, 1)
    vv = U[:, 1:]
    s = np.linalg.norm(vv, axis=1)
    t = np.arccos(a)
    h = np.minimum(1.0, np.minimum(t / t0, (np.pi - t) / t0))
    w = vv / np.maximum(s, 1e-15)[:, None]
    m = c * h[:, None] * np.concatenate([-np.sin(t)[:, None], np.cos(t)[:, None] * w], axis=1)
    return m + U / 2, m - U / 2


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def margins(X: np.ndarray, Y: np.ndarray, W: np.ndarray, k: int) -> np.ndarray:
    Dn = np.array([(W[k] - W[j]) / np.linalg.norm(W[k] - W[j]) for j in range(5) if j != k])
    return np.minimum((X @ Dn.T).min(1), (Y @ Dn.T).min(1))


def main() -> None:
    nrot, nsamp, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rng0 = np.random.default_rng(12345)
    U = rng0.normal(size=(nsamp, 4))
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    for rs in sys.argv[4:]:
        r = float(rs)
        c = np.sqrt(r - 0.25)
        t0 = t0_for(c)
        X, Y = chords(U, c, t0)
        rng = np.random.default_rng(seed)
        tot = 0
        anyb = 0
        refined = 0
        for _ in range(nrot):
            W = V @ haar(rng).T
            nb = 0
            for k in range(5):
                mg = margins(X, Y, W, k)
                best = int(np.argmax(mg))
                if mg[best] > 0:
                    nb += 1
                    continue
                if mg[best] < -0.08:
                    continue
                refined += 1
                def f(z: np.ndarray) -> float:
                    u = z / np.linalg.norm(z)
                    x, y = chords(u[None], c, t0)
                    return -float(margins(x, y, W, k)[0])
                ok = False
                for idx in np.argsort(-mg)[:3]:
                    res = minimize(f, U[idx], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 400})
                    if -res.fun > 1e-9:
                        ok = True
                        break
                nb += ok
            tot += nb
            anyb += nb > 0
        print(f"r = {r:.5f} c = {c:.5f} t0 = {t0:.4f} (capturable t in [{t0 * 0.2236068 / c:.3f}, pi - that])  "
              f"E_1 >= {tot / nrot:.4f}  P(some bad) >= {anyb / nrot:.4f}  ({nrot} rot, {nsamp} chords, {refined} refines)",
              flush=True)


if __name__ == "__main__":
    main()
