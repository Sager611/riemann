"""Min-distance pilots for neutral traps of the two original reserve repairs."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from sys import argv

import numpy as np
from chain_check import B, J, fixture
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize

Vector = NDArray[np.float64]
P = np.array([[float((q.lo + q.hi) / 2) for q in p] for p in fixture(mutate=False)[0]])
METRIC = np.array([0.5] * 8 + [1.0])
QUAD = P**2 @ METRIC
W = float(1 - B)


def fit(hue: int, targets: tuple[int, ...]) -> None:
    """Give a numerical affine bound and one actual quadratic fit."""
    linear = -2 * (P * METRIC)
    demands = np.array(targets)
    hull = np.c_[linear, np.ones(len(P)), np.zeros(len(P))]
    ask = np.c_[-linear[demands], -np.ones(len(demands)), np.ones(len(demands))]
    rows = np.eye(8) - np.eye(8)[hue]
    label = np.c_[rows, np.zeros((8, 3))]
    mass = np.array([1.0] * 8 + [0.0] * 3)
    r = np.array([0.0] * 10 + [-1.0])
    res = linprog(r, A_ub=np.vstack((hull, ask, label)), b_ub=np.hstack((1 - QUAD, QUAD[demands], np.zeros(8))),
                  A_eq=mass[None, :], b_eq=[1.0], bounds=[(-0.5, 1.0)] * 8 + [(-W, W), (0.0625, 0.625), (0, 1)],
                  method="highs", options={"parallel": False, "threads": 1})
    if not res.success:
        print(f"label {hue}, {targets}: LP {res.message}")
        return

    def actual(y: Vector) -> Vector:
        return (y[:9] - P)**2 @ METRIC

    def cons(y: Vector) -> Vector:
        d = actual(y)
        return np.hstack((1 - d, d[demands] - y[-1], -rows @ y[:8]))

    q = minimize(lambda y: -float(y[-1]), np.append(res.x[:9], 0.75), method="SLSQP",
                 constraints=({"type": "eq", "fun": lambda y: sum(y[:8]) - 1}, {"type": "ineq", "fun": cons}),
                 bounds=[(-0.5, 1.0)] * 8 + [(-W, W), (0, 1)], options={"ftol": 1e-11, "maxiter": 140})
    print(f"label {hue}, {targets}: LP cap {res.x[-1]:.9f}; actual {q.x[-1]:.9f}, violation {-min(cons(q.x)):.1g}")
    if res.x[-1] < 0.9999:
        y = res.ineqlin.marginals
        print(tuple((i, round(-float(v) * 1000)) for i, v in enumerate(y) if v < -1e-4))


def symmetric() -> None:
    """Find a symmetric two-extra trap of the two prescribed neutral profiles."""
    a, b, keep = P[9], P[30], np.delete(P, [9, 12, 30], axis=0)
    reflect = np.array([*J, 8])
    flip = np.array([1] * 8 + [-1])
    rng = np.random.default_rng(223)

    def eq(y: Vector) -> Vector:
        x = y[:9]
        return np.array((sum(x[:8]) - 1, (x - a)**2 @ METRIC - 1, (x - b)**2 @ METRIC - 1, x[4] - x[7]))

    def con(y: Vector) -> Vector:
        x = y[:9]
        return np.hstack((1 - y[-1] - ((x - keep)**2 @ METRIC),
                         1 - y[-1] - ((x - x[reflect] * flip)**2 @ METRIC),
                         [x[4] - x[i] - 0.002 for i in range(7) if i != 4]))

    for _ in range(10):
        v = 0.08 * rng.standard_normal(9)
        v[:8] += 0.05
        v[[4, 7]] += 0.3
        v[8] = -0.31
        run = minimize(lambda y: -float(y[-1]), np.append(v, 0.0), method="SLSQP",
                       constraints=({"type": "eq", "fun": eq}, {"type": "ineq", "fun": con}),
                       bounds=[(-0.5, 1.0)] * 8 + [(-W, W), (-1, 1)], options={"maxiter": 100, "ftol": 1e-11})
        err = max(float(np.max(np.abs(eq(run.x)))), -float(min(con(run.x))))
        if err < 1e-7:
            print(f"symmetric slack {run.x[-1]:.8f}")
            if run.x[-1] > 1e-4:
                print(tuple(round(float(y) * 10**9) for y in run.x[:9]))
                return


def main() -> None:
    """Test only the two missing neutral traps and the same-target join."""
    if argv[1:] == ["--symmetric"]:
        symmetric()
        return
    for k in (4, 5):
        for edges in ((9, 30), (9, 31), (9, 20)):
            fit(k, edges)


if __name__ == "__main__":
    main()
