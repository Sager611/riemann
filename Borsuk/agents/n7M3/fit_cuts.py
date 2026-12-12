"""Propose free-geometry repairs; certify separately with replay.py."""

# ruff: noqa: INP001
import argparse
import sys
import warnings
from functools import partial
from pathlib import Path
from typing import Final

import numpy as np
from families import ROOT_CUTS, TARGET_CUT, TRIANGLES, private_triples, triangle
from scipy.optimize import (  # type: ignore[import-untyped]
    OptimizeWarning,
    linprog,
    minimize,
)
from scipy.sparse import csr_matrix, hstack  # type: ignore[import-untyped]

HERE: Final = Path(__file__).resolve().parent
PREVIOUS: Final = HERE.parent / "n7M2"
sys.path[:0] = [str(HERE.parent / name) for name in ("n7M2", "n7M", "n7ineq")]

import fit as model  # noqa: E402
from fit_target import rooted  # noqa: E402
from polish import linearize  # noqa: E402
from polish import step as lp_step  # noqa: E402
from separate import Result, Vec, full_batch  # noqa: E402
from verify_strong import cuts  # noqa: E402

POWER_SWITCH: Final = 2
RESIDUAL: Final = 1e-9
LP_RESIDUAL: Final = .001
TRUST: Final = .00075
WINDOW: Final = 8


def trust_step(fit: model.Fit, x: Vec, radius: float) -> Vec | None:
    """Minimize linearized maximum residual in a bounded trust region."""
    h, jac, pair, cut = linearize(fit, x, .003)
    lhs = hstack((csr_matrix(jac), csr_matrix(-np.ones((len(h), 1)))), format="csr")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning,
                                message="Unrecognized options.*threads")
        sol = linprog([0.] * x.size + [1.], A_ub=lhs, b_ub=-h,
                      bounds=[(-radius, radius)] * x.size + [(-3e-6, None)],
                      method="highs-ds", options={"threads": 1, "time_limit": 8.})
    if not sol.success:
        return None
    dx: Vec = np.asarray(sol.x[:-1], dtype=np.float64)
    for scale in (1., .5, .25, .125):
        y = x + scale * dx
        fit.loss(y, 4)
        if max(fit.stats) < max(pair, cut) - RESIDUAL:
            sys.stdout.write(f"LP slack {sol.fun:.5g}, accepted at scale {scale}\n")
            return y
    return None


def repair(fit: model.Fit, x: Vec, power: int, iters: int, radius: float | None) -> Vec:
    """Try LP near feasibility, or use the rooted nonlinear penalty."""
    if max(fit.stats) < LP_RESIDUAL:
        if radius is not None:
            y = trust_step(fit, x, radius)
            if y is not None:
                return y
        elif max(fit.stats) < LP_RESIDUAL / 5:
            h, jac, _, _ = linearize(fit, x, .0015)
            dx: Vec | None = lp_step(h, jac, .025)
            if dx is not None:
                return x + dx
    res: Result = minimize(
        partial(rooted, fit, power=power), x, method="L-BFGS-B", jac=True,
        options={"maxiter": iters, "ftol": 1e-16, "gtol": 1e-12, "maxcor": 20},
    )
    return np.asarray(res.x, dtype=np.float64)


def main() -> None:
    """Keep the requested cuts and separate the baseline after each repair."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", choices=("one", "root", "triangles", "full"),
                   default="one")
    p.add_argument("--input", type=Path, default=PREVIOUS / "target6.json")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--triangle", type=int, action="append", default=[])
    p.add_argument("--private", type=int, action="append", default=[])
    p.add_argument("--trust", action="store_true")
    p.add_argument("--trust-radius", type=float, default=TRUST)
    p.add_argument("--rounds", type=int, default=4)
    p.add_argument("--iterations", type=int, default=135)
    p.add_argument("--goal", type=float, default=.692797)
    p.add_argument("--near", type=float, default=.0006)
    args = p.parse_args()
    model.ROOT = HERE
    f = model.Fit("joint", free=True, c=args.goal)
    key = {entry: j for j, entry in enumerate(f.keys)}
    fixed = list(cuts())
    fixed.extend({"one": [TARGET_CUT], "root": list(ROOT_CUTS),
                  "triangles": [*ROOT_CUTS, *(triangle(m) for m in TRIANGLES)],
                  "full": []}[args.mode])
    fixed.extend(triangle(m) for m in args.triangle)
    for m in args.private:
        fixed.extend(private_triples(m))
    f.active = {model.padded(sorted(key[t] for t in row)) for row in fixed}
    x: Vec = f.init(0, [args.input], 0., mid=False)
    scope = "full" if args.mode == "full" else "five"
    residuals: list[float] = []
    for iteration in range(args.rounds + 1):
        batch, _ = full_batch(f, x, scope, near=args.near)
        f.active.update(batch)
        f.prepare()
        rooted(f, x, 4)
        sys.stdout.write(f"step {iteration}: rows={len(f.active)}, "
                         f"pair/cut={f.stats}\n")
        sys.stdout.flush()
        residuals.append(max(f.stats))
        if residuals[-1] <= RESIDUAL:
            f.save(args.out, x)
            return
        if iteration >= WINDOW and residuals[-1] > .9 * residuals[-1-WINDOW]:
            break
        if iteration < args.rounds:
            power = 4 if iteration < POWER_SWITCH else 8
            radius = args.trust_radius if args.trust else None
            x = repair(f, x, power, args.iterations, radius)
    sys.exit("no numerical pass")


if __name__ == "__main__":
    main()
