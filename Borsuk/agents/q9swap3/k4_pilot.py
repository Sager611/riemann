"""Fit an unrestricted tetrahedron, testing every choice of paired initial hues."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import combinations
from sys import argv

import numpy as np
from chain_check import fixture
from port_candidates import Vector
from scipy.optimize import minimize

V = 4
D = 9
METRIC = np.array([0.5] * 8 + [1.0])
POINTS = np.array([[float((c.lo + c.hi) / 2) for c in p] for p in fixture(mutate=False)[0]])
EDGES = tuple(combinations(range(V), 2))
SIGNS = np.array([1.0, 1.0, -1.0, -1.0])


def distances(diffs: Vector) -> Vector:
    """Squared distances for arrays of relative barycentrics and heights."""
    return diffs**2 @ METRIC


def eq(x: Vector) -> Vector:
    """Mass and six unit edges."""
    p = x[:-1].reshape(V, D)
    return np.concatenate((p[:, :8].sum(axis=1) - 1, distances(np.array([p[i] - p[j] for i, j in EDGES])) - 1))


def eq_jac(x: Vector) -> Vector:
    """Analytic Jacobian of the affine and unit constraints."""
    p = x[:-1].reshape(V, D)
    out = np.zeros((V + len(EDGES), V * D + 1))
    for i in range(V):
        out[i, i * D : i * D + 8] = 1
    for k, (i, j) in enumerate(EDGES, V):
        diff = 2 * METRIC * (p[i] - p[j])
        out[k, i * D : (i + 1) * D] = diff
        out[k, j * D : (j + 1) * D] = -diff
    return out


def compatibility(x: Vector) -> Vector:
    """Every distance to the certified core is bounded by 1−slack."""
    p = x[:-1].reshape(V, D)
    return (1 - x[-1] - distances(p[:, None, :] - POINTS)).ravel()


def compat_jac(x: Vector) -> Vector:
    """Analytic core-distance Jacobian."""
    p = x[:-1].reshape(V, D)
    n = len(POINTS)
    out = np.zeros((V * n, V * D + 1))
    out[:, -1] = -1
    for i in range(V):
        out[i * n : (i + 1) * n, i * D : (i + 1) * D] = 2 * METRIC * (POINTS - p[i])
    return out


def labels(h: int, k: int) -> Vector:
    """Weak maximum and sign inequalities, one unknown height per point."""
    out = np.zeros((32, V * D + 1))
    idx = 0
    for i, c in enumerate((h, k, h, k)):
        for j in range(8):
            if c != j:
                out[idx, i * D + c] = 1
                out[idx, i * D + j] = -1
                idx += 1
        out[idx, i * D + 8] = SIGNS[i]
        idx += 1
    return out


def radial(shift: float, *, counter: bool = False, height: bool = False) -> None:
    """Maximise radial sum or minimise height separation on a unit pair."""
    rng = np.random.default_rng(42)
    origin = np.array([0.125 - shift] * 4 + [0.125 + shift] * 4 + [0.0])
    for h in ((4,) if counter else range(8)):
        mat = labels(h, h)[[*(range(8)), *(range(16, 24))], :][:, [*range(D), *range(2 * D, 3 * D)]]
        const = np.zeros((2, 2 * D))
        const[0, :8] = const[1, D : D + 8] = 1

        def eq2(x: Vector, mass_rows: Vector = const) -> Vector:
            p, q = x.reshape(2, D)
            return np.append(mass_rows @ x - 1, distances(p - q) - 1)

        def comp(x: Vector) -> Vector:
            return (1 - distances(x.reshape(2, D)[:, None, :] - POINTS)).ravel()

        def core(x: Vector, local: Vector = mat) -> Vector:
            return np.append(comp(x), local @ x)

        def obj(x: Vector) -> float:
            if height:
                return float(x[8] - x[17])
            return -float(np.sum(distances(x.reshape(2, D) - origin)))

        best = -10.0
        for wave in (0.30, 0.52, 0.05):
            a = np.ones((2, D)) * (1 - wave) / 8
            a[:, h] += wave
            a[:, 8] = np.array([0.38, -0.38])
            a[:, :8] += rng.normal(0, 0.04, (2, 8))
            res = minimize(obj, a.ravel(), method="SLSQP", constraints=(
                {"type": "eq", "fun": eq2}, {"type": "ineq", "fun": core},
            ), options={"ftol": 1e-10, "maxiter": 150})
            if max(float(np.max(np.abs(eq2(res.x)))), -float(np.min(core(res.x)))) < 1e-7:
                best = max(best, -float(res.fun))
                if counter and best > 0.78:
                    def band(v: Vector, local: Vector = mat) -> Vector:
                        return np.hstack((comp(v[:-1]) - v[-1], local @ v[:-1] - 0.001, -obj(v[:-1]) - 0.77))
                    strict = minimize(lambda v: -v[-1], np.append(res.x, 0.0), method="SLSQP", constraints=(
                        {"type": "eq", "fun": lambda v: eq2(v[:-1])}, {"type": "ineq", "fun": band},
                    ), options={"ftol": 1e-11, "maxiter": 150})
                    if strict.x[-1] > 1e-4 and np.min(band(strict.x)) > -1e-8 and np.max(np.abs(eq2(strict.x[:-1]))) < 1e-8:
                        x, y = strict.x[:-1].reshape(2, D)
                        print(f"positive core slack {strict.x[-1]:.7f}")
                        print(tuple(round(float(c) * 10**9) for c in (x + y)[1:] / 2))
                        print(tuple(round(float(c) * 10**9) for c in (x - y)[1:] / 2))
                        return
        print(f"{'height separation' if height else 'radial sum'}, hue {h}: {abs(best):.9f}")


def main() -> None:
    """One asymmetric start for every hue pairing; positive slack emits a seed."""
    if argv[1:] == ["--radial"]:
        radial(0.0)
        return
    if argv[1:] == ["--height"]:
        radial(0.0, height=True)
        return
    if argv[1:] == ["--counter"]:
        radial(0.0, counter=True)
        return
    rng = np.random.default_rng(8)
    objective = np.array([0.0] * (V * D) + [-1.0])
    best = (-100.0, (-1, -1))
    for h, k in combinations(range(8), 2):
        a = rng.normal(0, 0.12, (V, D))
        a[:, :8] += 0.045
        a[range(V), (h, k, h, k)] += 0.64
        a[:, 8] = 0.34 * SIGNS
        mat = labels(h, k)
        row = minimize(lambda x: objective @ x, np.append(a.ravel(), 0), jac=lambda _: objective,
                       method="SLSQP", constraints=(
                           {"type": "eq", "fun": eq, "jac": eq_jac},
                           {"type": "ineq", "fun": compatibility, "jac": compat_jac},
                           {"type": "ineq", "fun": lambda x, m=mat: m @ x, "jac": lambda _, m=mat: m},
                       ), options={"ftol": 1e-9, "maxiter": 180})
        err = max(float(np.max(np.abs(eq(row.x)))), -float(np.min(compatibility(row.x))), -float(np.min(mat @ row.x)))
        slack = float(row.x[-1])
        print(f"{h}{k}: {slack:+.7f} residual={err:.1e}")
        if err < 1e-7:
            best = max(best, (slack, (h, k)))
        if slack > 1e-5 and err < 1e-7 and np.min(mat @ row.x) > 1e-6:
            print(tuple(tuple(round(float(c) * 10**9) for c in p) for p in row.x[:-1].reshape(V, D)))
            break
    print(f"Best fit meeting numeric tolerance: {best}")


if __name__ == "__main__":
    main()
