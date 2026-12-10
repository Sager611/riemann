"""Degree-two moment pilot, not a certificate of a four-point input."""

# /// script
# dependencies = ["cvxpy", "numpy", "scipy"]
# ///

import cvxpy as cp
import numpy as np
from chain_check import B
from k4_pilot import EDGES, METRIC, POINTS, SIGNS, D, V, labels
from port_candidates import Vector


def inequalities() -> Vector:
    """Linear constraints for the degree-two product rows of the lift."""
    rows = [np.hstack((0.0, row[:-1])) for row in labels(4, 5)]
    for i in range(V):
        bounds = [(0.5, 1.0)] * 8 + [(0.0, float(1 - B))]
        for j, (lo, hi) in enumerate(bounds):
            low, up = np.zeros(V * D + 1), np.zeros(V * D + 1)
            sign = 1 if j < 8 else SIGNS[i]
            low[0], low[1 + i * D + j] = lo, sign
            up[0], up[1 + i * D + j] = hi, -sign
            rows.extend((low, up))
    return np.array(rows)


def main() -> None:
    """Pilot one neutral hue pairing with all core distances and product rows."""
    z = cp.Variable((V * D + 1, V * D + 1), symmetric=True)
    cutoff = cp.Variable()
    mass = np.zeros((V, V * D + 1))
    rows = inequalities()
    constraints = [z >> 0, z[0, 0] == 1, rows @ z[:, 0] >= 0]
    for i in range(V):
        block = np.vstack((rows[8 * i : 8 * i + 8], rows[32 + 18 * i : 50 + 18 * i]))
        constraints.append(block @ z @ block.T >= 0)
    for i, j in EDGES:
        constraints.append(rows[8 * i : 8 * i + 8] @ z @ rows[8 * j : 8 * j + 8].T >= 0)
    sq = []
    for i in range(V):
        mass[i, 0] = -1
        mass[i, 1 + D * i : 9 + D * i] = 1
        idx = slice(1 + D * i, 1 + D * (i + 1))
        sq.append(METRIC @ cp.diag(z[idx, idx]))
        off = POINTS**2 @ METRIC
        cp_offset = cp.Constant(off)
        constraints.append(sq[i] - 2 * (POINTS * METRIC) @ z[idx, 0] + cp_offset <= 1)
    constraints.append(mass @ z == 0)
    for i, j in EDGES:
        a, b = (slice(1 + D * k, 1 + D * (k + 1)) for k in (i, j))
        d = sq[i] + sq[j] - 2 * METRIC @ cp.diag(z[a, b])
        constraints.extend((d <= 1, d >= cutoff))
    prob = cp.Problem(cp.Maximize(cutoff), constraints)
    print("Built SDP", flush=True)
    value = prob.solve(solver="SCS", eps=2e-5, max_iters=500, canon_backend="SCIPY")
    print(f"Hue (4,5) relaxed far cap: {value!r}, status {prob.status}")


if __name__ == "__main__":
    main()
