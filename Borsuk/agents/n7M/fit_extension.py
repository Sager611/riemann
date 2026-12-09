"""Find a quadratic slack-product bound; only check_extension.py proves it."""

import json
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

from check_extension import MON, N, ROUND, slacks


def main() -> None:
    s = np.asarray(slacks(), dtype=np.float64)
    i, j = np.triu_indices(len(s))
    a, b = s[i], s[j]
    ps = np.asarray([a[:, 0]*b[:, 0], *(a[:, 0]*b[:, k] + a[:, k]*b[:, 0] for k in range(1, N)),
                     *(a[:, k]*b[:, m] + (a[:, m]*b[:, k] if k != m else 0) for k, m in MON)])
    rhs = [0]*(N-1) + [-2]*len(MON)
    print(f"{len(s)} slacks, {len(i)} products, {len(rhs)} equalities", flush=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads")
        y = linprog(ps[0], A_eq=ps[1:], b_eq=rhs, bounds=(0, None), method="highs-ds",
                    options={"time_limit": 45., "threads": 1, "primal_feasibility_tolerance": 1e-9,
                             "dual_feasibility_tolerance": 1e-9})
    print(f"status={y.status} bound={y.fun}", flush=True)
    if not y.success or y.fun >= 1:
        return
    terms = [[int(i[k]), int(j[k]), round(float(x)*ROUND)] for k, x in enumerate(y.x) if round(float(x)*ROUND)>0]
    if len(terms) > 280:
        raise ValueError("support exceeds stop threshold")
    Path(__file__).with_name("extension_sos.json").write_text(json.dumps(terms) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
