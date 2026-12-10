"""One numerical warm start; verify_strong.py alone decides the candidate."""

# ruff: noqa: INP001
import sys
from pathlib import Path
from typing import Protocol

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize  # type: ignore[import-untyped]
from verify_strong import SOURCE, cuts

# isort: split
from fit import TARGET, Fit, padded


class Result(Protocol):
    """Fields used from the untyped SciPy result."""

    x: NDArray[np.float64]
    nit: int


def main() -> None:
    """Release every centre and fit only the 451 listed cuts."""
    f = Fit("joint", free=True, c=TARGET - 1e-4)
    index = {key: i for i, key in enumerate(f.keys)}
    f.active = {padded(sorted(index[key] for key in cut)) for cut in cuts()}
    f.prepare()
    x0 = f.init(0, [SOURCE / "joint_free_skeleton_orbit.json"], 0.0, mid=False)
    f.loss(x0, 2)
    sys.stdout.write(f"initial pair/cut excess: {f.stats}\n")
    y: Result = minimize(
        f.loss,
        x0,
        args=(2,),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 900, "gtol": 1e-11, "ftol": 1e-16},
    )
    x = np.asarray(y.x, dtype=np.float64)
    f.loss(x, 2)
    sys.stdout.write(f"iterations={y.nit}; final pair/cut excess: {f.stats}\n")
    f.save(Path(__file__).with_name("strong.json"), x)


if __name__ == "__main__":
    main()
