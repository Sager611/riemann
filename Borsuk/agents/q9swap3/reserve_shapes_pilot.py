"""Fit the first reserve-critical graphs beyond the paired K4 to the 60-site witness."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import combinations
from sys import argv

import numpy as np
from chain_check import fixture
from numpy.typing import NDArray
from scipy.optimize import minimize

Vector = NDArray[np.float64]
CORE, _, OLD, _ = fixture(mutate=False)
PTS = np.array([[float((v.lo + v.hi) / 2) for v in p] for p in CORE])
M = np.array([0.5] * 8 + [1.0])


def fit(guess: Vector, pairs: tuple[tuple[int, int], ...], colours: tuple[int, ...], signs: Vector) -> tuple[float, float, Vector]:
    """Maximise strict slack to the fixed witness and all requested nonedges."""
    n = len(guess)
    extras = tuple(sorted(set(combinations(range(n), 2)) - set(pairs)))
    ri, rj = (np.array(q, dtype=np.int64) for q in zip(*pairs, strict=True))
    ui, uj = (np.array(q, dtype=np.int64) for q in zip(*extras, strict=True))
    other = np.array([[j for j in range(8) if j != c] for c in colours])
    linear = np.zeros((n, n * 9 + 1))
    mono = np.zeros((8 * n, n * 9 + 1))
    for i in range(n):
        linear[i, 9*i : 9*i+8] = 1
        for k, j in enumerate(other[i]):
            mono[8*i+k, 9*i+colours[i]], mono[8*i+k, 9*i+j] = 1, -1
        mono[8*i+7, 9*i+8] = signs[i]
    target = np.array([0.0] * (n * 9) + [-1.0])

    def eq(x: Vector) -> Vector:
        points = x[:-1].reshape(n, 9)
        return np.hstack((linear @ x - 1, (points[ri] - points[rj])**2 @ M - 1))

    def eqj(x: Vector) -> Vector:
        points = x[:-1].reshape(n, 9)
        jac = np.zeros((n + len(ri), n * 9 + 1))
        jac[:n] = linear
        for k, (i, j) in enumerate(pairs, n):
            diff = 2 * M * (points[i] - points[j])
            jac[k, 9*i:9*i+9], jac[k, 9*j:9*j+9] = diff, -diff
        return jac

    def con(x: Vector) -> Vector:
        points = x[:-1].reshape(n, 9)
        cb = 1 - x[-1] - (points[:, None] - PTS)**2 @ M
        cn = 1 - x[-1] - (points[ui] - points[uj])**2 @ M
        return np.hstack((cb.ravel(), cn, mono @ x - 1e-5))

    def conj(x: Vector) -> Vector:
        points = x[:-1].reshape(n, 9)
        rows = n * len(PTS)
        jac = np.zeros((rows + len(ui) + len(mono), n*9+1))
        jac[: rows+len(ui), -1] = -1
        jac[rows+len(ui) :] = mono
        for i in range(n):
            jac[i*len(PTS):(i+1)*len(PTS), 9*i:9*i+9] = 2 * M * (PTS - points[i])
        for k, (i, j) in enumerate(extras, rows):
            diff = 2 * M * (points[j] - points[i])
            jac[k, 9*i:9*i+9], jac[k, 9*j:9*j+9] = diff, -diff
        return jac

    res = minimize(lambda x: float(target @ x), np.append(guess.ravel(), 0.0), jac=lambda _x: target, method="SLSQP",
                   constraints=({"type": "eq", "fun": eq, "jac": eqj}, {"type": "ineq", "fun": con, "jac": conj}),
                   options={"ftol": 2e-11, "maxiter": 150})
    err = max(float(max(abs(eq(res.x)))), -float(min(con(res.x))))
    return float(res.x[-1]), err, res.x[:-1].reshape(n, 9)


def run_five() -> None:
    """The five-point star and pair encode all four shore conflicts, without K4."""
    demand = tuple(sorted({(0, 2), (1, 2), (3, 4), (2, 4), (2, 3), (0, 4), (1, 3)}))
    signs = np.array([1, 1, -1, 1, -1])
    rng = np.random.default_rng(352)
    for h, j in ((4, 5), (0, 3), (0, 4)):
        col = (h, h, h, j, j)
        for _ in range(2):
            a = rng.normal(0, 0.115, (5, 9))
            a[:, :8] += 0.05
            a[range(5), col] += 0.55
            a[:, 8] = signs * (0.2 + rng.random(5)*0.21)
            slack, err, pts = fit(a, demand, col, signs)
            print(f"5, labels {(h, j)}: slack {slack:.10f}, residual {err:.2g}")
            if slack > 1e-6 and err < 2e-10:
                print(tuple(tuple(round(float(x)*10**10) for x in p) for p in pts))
                return


def run_eight() -> None:
    """True near-unit gate-layer core with slack to every parent and private blocker."""
    ids = (8, 10, 13, 14, 18, 19, 23, 25)
    col = (6, 6, 4, 4, 4, 4, 6, 6)
    original = PTS[list(ids)]
    signs = np.sign(original[:, 8])
    contacts = tuple((i, j) for i, j in combinations(range(8), 2) if (ids[i], ids[j]) in OLD)
    rng = np.random.default_rng(6)
    for eps in (0.008, 0.028, 0.055):
        guess = (1 - eps) * original + eps * PTS[list(col)] + eps * rng.standard_normal((8, 9))
        slack, err, pts = fit(guess, contacts, col, signs)
        print(f"8: slack {slack:.10f}, residual {err:.2g}")
        if slack > 5e-7 and err < 2e-10:
            print(tuple(tuple(round(float(x)*10**10) for x in p) for p in pts))
            return


if __name__ == "__main__":
    if argv[1:] == ["--eight"]:
        run_eight()
    else:
        run_five()
