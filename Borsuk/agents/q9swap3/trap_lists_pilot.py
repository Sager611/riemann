"""Test a neutral trap's possible actual frozen deletions, not all nearby labels."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

import numpy as np
from chain_check import T2, fixture, support
from neutral_trap_geometry import traps
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize

Vector = NDArray[np.float64]
METRIC = np.array([0.5] * 8 + [1.0])


def main() -> None:
    """Read the optimistic affine cap and then search for a real blocker if needed."""
    pts, initial, _, _ = fixture(mutate=False)
    z = traps(pts)
    p = np.array([[float((x.lo+x.hi)/2) for x in v] for v in (*pts, *z)])
    row = np.c_[-2 * (p * METRIC), np.ones(len(p))]
    off = (p**2) @ METRIC
    mass = np.array([1.0] * 8 + [0.0] * 2)
    for target in (60, 61):
        for hue in range(8):
            if hue == target - 56:
                continue
            hs = [i for i, v in enumerate(pts[:28]) if hue in support(v)]
            hs.extend(i for i, q in enumerate((*initial, 4, 5, 6, 7)) if i >= 28 and q == hue)
            bound = np.ones(len(p))
            bound[hs] = float(T2)
            lab = np.eye(8) - np.eye(8)[hue]
            a = np.vstack((row, np.c_[lab, np.zeros((8, 2))]))
            lim = np.hstack((bound - off, np.zeros(8)))
            r = linprog(-row[target], A_ub=a, b_ub=lim, A_eq=mass[None, :], b_eq=[1.0],
                        bounds=[(-0.5, 1.0)] * 8 + [(-0.53, 0.53), (0.0625, 0.625)], method="highs",
                        options={"threads": 1, "parallel": False})
            if not r.success:
                print(target, hue, r.message)
                continue
            cap = -r.fun + off[target]
            print(f"trap {target} hue {hue}: affine {cap:.9f}", end=" ")
            if cap < 0.999:
                print(tuple((i, round(-float(v) * 10**5)) for i, v in enumerate(r.ineqlin.marginals) if v < -1e-5))
                continue

            def constraints(x: Vector, b: Vector = bound, labs: Vector = lab) -> Vector:
                return np.hstack((b - (x - p)**2 @ METRIC, -labs @ x[:8]))

            def obj(x: Vector, y: Vector = p[target]) -> float:
                return -float((x - y)**2 @ METRIC)

            rr = minimize(obj, r.x[:9], method="SLSQP", bounds=[(-0.5, 1.0)] * 8 + [(-0.53, 0.53)],
                          constraints=({"type": "eq", "fun": lambda x: sum(x[:8]) - 1}, {"type": "ineq", "fun": constraints}),
                          options={"ftol": 1e-10, "maxiter": 90})
            print(f"actual {-rr.fun:.9f}, residual {-min(constraints(rr.x)):.1g}")


if __name__ == "__main__":
    main()
