"""Numerical test: can a neutral borrower join both opposing rows and an old layer?"""

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize

from chain_check import fixture
from pilot import distances

Vector = NDArray[np.float64]
BOX = fixture(mutate=False)[0]
OLD = np.array([[float((q.lo + q.hi) / 2) for q in p] for p in BOX])
TARGETS = (9, 30, 31)


def singleton(colour: int) -> None:
    """Max-min fit for one negative neutral borrower; LP is a relaxation."""
    demand = OLD[list(TARGETS)]
    mx = np.array([np.eye(8)[k] - np.eye(8)[colour] for k in range(8) if k != colour])

    def constraints(p: Vector) -> Vector:
        return np.hstack((
            1 - distances(p[:-1] - OLD), distances(p[:-1] - demand) - p[-1], -mx @ p[:8], -p[8],
        ))

    x = np.array([-0.09, -0.09, 0.26, 0.12, 0.26, -0.09, 0.34, 0.29, -0.34, 0.8])
    for _i in range(2):
        r = minimize(lambda p: -p[-1], x, method="SLSQP", constraints=(
            {"type": "ineq", "fun": constraints}, {"type": "eq", "fun": lambda p: sum(p[:8]) - 1},
        ), options={"maxiter": 160, "ftol": 1e-10})
        print(colour, "SLSQP", round(float(r.x[-1]), 10), float(constraints(r.x).min()), r.message)
        x[:9] = OLD[28] + 0.02 * np.cos(np.arange(9))

    for ref in (OLD, OLD[:32]):
        linear = np.column_stack((-ref[:, :8], -2 * ref[:, 8], np.ones(len(ref)), np.zeros(len(ref))))
        lm = np.column_stack((mx, np.zeros((len(mx), 3))))
        ld = -linear[list(TARGETS)]
        ld[:, -1] = 1
        uc = np.vstack((linear, ld, lm))
        n = distances(ref)
        bc = np.hstack((1 - n, n[list(TARGETS)], np.zeros(len(mx))))
        obj = np.zeros(11)
        obj[-1] = -1
        lp = linprog(obj, A_ub=uc, b_ub=bc, A_eq=[[*([1] * 8), 0, 0, 0]], b_eq=[1],
                     bounds=[(-0.5, 1)] * 8 + [(-0.53, 0), (0, 0.625), (0, 1)], method="highs", options={"threads": 1})
        if lp.success:
            print(colour, len(ref), "LP relaxed", round(float(lp.x[-1]), 10),
                  [(k, round(float(v), 9)) for k, v in enumerate(lp.ineqlin.marginals) if abs(v) > 1e-6])
        else:
            print(lp.message)


if __name__ == "__main__":
    for c in (4, 5):
        singleton(c)
