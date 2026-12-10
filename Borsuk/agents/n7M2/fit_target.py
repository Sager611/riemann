# /// script
# dependencies = ["numpy", "scipy"]
# ///
"""Bounded rooted-power continuation for the target and exchange diagnostic."""

import argparse
import sys
from functools import partial
from pathlib import Path
from typing import Final

import numpy as np
from check_exchange import exchange
from scipy.optimize import minimize  # type: ignore[import-untyped]
from separate import ROOT, Result, Vec, full_batch
from verify_strong import cuts

# isort: split
import fit as model

STOP: Final = 1e-9
MAX_ROUNDS: Final = 12
UNROOTED: Final = 4


def rooted(fit: model.Fit, x: Vec, power: int) -> tuple[float, Vec]:
    """Use the same rooted objective even at power four."""
    f, g = fit.loss(x, power)
    if power > UNROOTED or f <= 0:
        return f, g
    score = f**(1/power)
    return score, g / (power * score**(power-1))


def main() -> None:
    """Export only numerical passes; exact replay is separate."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=ROOT / "five_6935.json")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--goal", type=float, default=.692795)
    p.add_argument(
        "--rounds", type=int, choices=range(MAX_ROUNDS + 1), default=MAX_ROUNDS,
    )
    p.add_argument("--dump", type=Path)
    p.add_argument("--exchange", action="store_true")
    args = p.parse_args()
    model.ROOT = ROOT
    fit = model.Fit("joint", free=True, c=args.goal)
    key = {t: j for j, t in enumerate(fit.keys)}
    selected = [*cuts(), *(sorted(exchange()) if args.exchange else ())]
    fit.active = {model.padded(sorted(key[t] for t in c)) for c in selected}
    x = (np.load(args.input) if args.input.suffix == ".npy" else
         fit.init(0, [args.input], 0.0, mid=False)).ravel()
    for step in range(args.rounds + 1):
        batch, (_, _, gap) = full_batch(fit, x, "five", near=.0006)
        fit.active.update(batch)
        fit.prepare()
        rooted(fit, x, UNROOTED)
        sys.stdout.write(f"step={step}; pair,cut={fit.stats}; near={gap:.7g}; "
                         f"active={len(fit.active)}\n")
        sys.stdout.flush()
        strict = max(fit.stats) <= STOP
        if strict or step == args.rounds:
            if strict:
                fit.save(args.out, x)
            if args.dump is not None:
                np.save(args.dump, x)
            return
        power = 4 if step < args.rounds // 2 else 8
        result: Result = minimize(
            partial(rooted, fit, power=power), x, method="L-BFGS-B", jac=True,
            options={"maxiter": 190, "ftol": 1e-16, "gtol": 1e-12},
        )
        x = np.asarray(result.x, dtype=np.float64)


if __name__ == "__main__":
    main()
