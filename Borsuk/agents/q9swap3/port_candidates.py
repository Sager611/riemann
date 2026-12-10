"""Suggest rational seeds for old-port blockers, optionally joined to an anchor."""

from itertools import product

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from chain_check import J, fixture
from pilot import distances

Vector = NDArray[np.float64]
BOX = fixture(mutate=False)[0]
POINTS = np.array([[float((q.lo + q.hi) / 2) for q in p] for p in BOX])
PERM = (*J, 8)
SIGN = np.array([1.0] * 8 + [-1.0])
ORIGIN = np.array([0.125] * 8 + [0.0])


def candidate(target: int, label: int, pin: int) -> tuple[float, Vector]:
    """Fit target contact and a coherent optional anchor lock."""
    ref = POINTS[target]
    keep = np.ones(len(POINTS), dtype=bool)
    keep[target] = False
    twin = 11 if target == 9 and label == 5 else 12 if target == 9 and label == 4 else -1
    tied = 11 - label if twin >= 0 else -1
    if twin >= 0:
        keep[twin] = False
    if pin >= 0:
        keep[pin] = False
    other = POINTS[keep]
    offsets = np.array([np.eye(8)[label] - np.eye(8)[i] for i in range(8) if i not in (label, tied)])

    def eq(flat: Vector) -> Vector:
        www = flat[:9]
        values = (www[:8].sum() - 1, float(distances(www - ref)) - 1)
        if pin >= 0:
            values = (*values, float(distances(www - POINTS[pin])) - 1)
        if tied >= 0:
            values = (*values, www[label] - www[tied])
        return np.array(values)

    def inequality(flat: Vector) -> Vector:
        www = flat[:9]
        return np.hstack((1 - flat[-1] - distances(www - other), offsets @ www[:8] - 0.0008,
                          1 - flat[-1] - distances(www - www[list(PERM)] * SIGN)))

    guess = 0.6 * POINTS[label] + 0.4 * ORIGIN
    guess[-1] = -0.75 * ref[8]
    starts = [guess]
    for z in sorted(POINTS[8:28], key=lambda point: -distances(ref - point)):
        if z[label] >= max(z[:8]) - 1e-5:
            starts.append(z * 0.97 + 0.03 * POINTS[label])
        if len(starts) >= 3:
            break
    best = (-100.0, guess)
    for x in starts:
        res = minimize(lambda y: -y[-1], np.append(x, 0.01), method="SLSQP", constraints=(
            {"type": "eq", "fun": eq}, {"type": "ineq", "fun": inequality},
        ), options={"maxiter": 110, "ftol": 1e-10})
        if res.x[-1] > best[0] and np.max(np.abs(eq(res.x))) < 1e-7 and np.min(inequality(res.x)) > -1e-7:
            best = (float(res.x[-1]), res.x[:9])
    return best


def main() -> None:
    """Propose a bounded set of single and pinned blockers; retain negative outcomes."""
    for target, hue, pin_on in product((9, 13), range(1, 8), (False, True)):
        if target == 9 and hue in (4, 5) and pin_on:
            continue
        pin = hue ^ 1 if pin_on else -1
        slack, y = candidate(target, hue, pin)
        if slack > 0.00005:
            result = (target, hue, pin, int(np.sign(y[8] - POINTS[target, 8])), tuple(round(float(a) * 10**9) for a in y[1:8]))
            print(f"{result}, # {slack:.6f}")
        else:
            print(f"# no positive slack: {target} {hue} {pin} {slack:.6f}")


if __name__ == "__main__":
    main()
