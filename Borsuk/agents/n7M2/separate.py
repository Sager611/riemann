"""Numerical batch separation; certificates must pass verify_family.py."""

# ruff: noqa: INP001
import argparse
import sys
from collections import Counter
from pathlib import Path
from typing import Final, Protocol

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize  # type: ignore[import-untyped]

from cut_family import N, in_five_fold

ROOT: Final = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "n7M"))
sys.path.insert(0, str(ROOT.parent / "n7ineq"))

import fit as model  # noqa: E402
from verify_strong import cuts  # noqa: E402

Vec = NDArray[np.float64]
Cut = tuple[int, ...]
LIMIT: Final = 750_000
KEEP: Final = 16000


class Result(Protocol):
    """Used fields of optimizer return value."""

    x: Vec
    nit: int


def private_count(masks: list[int]) -> int:
    """Count labels appearing in exactly one row."""
    return sum(sum(bool(mask & (1 << i)) for mask in masks) == 1 for i in range(N))


def full_batch(
    fit: model.Fit, x: Vec, scope: str,
) -> tuple[list[Cut], tuple[int, int, float]]:
    """Enumerate all numerical conflicts in the scope, rejecting truncated scans."""
    u = fit.centres(x)[0]
    g = u @ u.T
    counts = np.zeros(2, dtype=np.int32)
    out = np.empty((KEEP, N), dtype=np.int32)
    ds = np.empty(KEEP, dtype=np.float64)
    max_size = 5 if scope == "five" else N
    stop = fit.scan(fit.n, g, fit.mi, fit.c, LIMIT, KEEP, max_size, counts, out, ds)
    if counts[0] >= LIMIT or stop != counts[1]:
        sys.exit(f"truncated scan at {counts.tolist()}")
    batch: list[Cut] = []
    worst = 0.0
    for row, d in zip(out[:stop], ds[:stop], strict=True):
        ids = [int(i) for i in row if i >= 0]
        keys = [fit.keys[j] for j in ids]
        masks = [m for _, m in keys]
        family = in_five_fold(len(ids), private_count(masks))
        mixed = len(ids) >= 3 and len({t for t, _ in keys}) == 2
        if scope == "full" or family or (scope == "mixed" and mixed):
            batch.append(tuple(int(i) for i in row))
            worst = max(worst, float(d - fit.c**2))
    sizes = Counter(sum(i >= 0 for i in row) for row in batch)
    sys.stdout.write(f"scan {counts.tolist()} kept={len(batch)} {sorted(sizes.items())}; ")
    return batch, (int(counts[0]), len(batch), worst)


def main() -> None:
    """Fit with the entire detected batch; only the exact replay can pass."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--goal", type=float, default=433/625-1e-5)
    cli.add_argument("--scope", choices=("five", "mixed", "full"), default="five")
    cli.add_argument("--input", type=Path, default=ROOT.parent / "n7ineq" / "strong.json")
    cli.add_argument("--out", type=Path)
    cli.add_argument("--dump", type=Path)
    cli.add_argument("--rounds", type=int, default=0)
    cli.add_argument("--iterations", type=int, default=140)
    args = cli.parse_args()
    model.ROOT = ROOT
    fit = model.Fit("joint", free=True, c=args.goal)
    key = {entry: j for j, entry in enumerate(fit.keys)}
    fit.active = {model.padded(sorted(key[t] for t in cut)) for cut in cuts()}
    fit.prepare()
    x = (np.load(args.input) if args.input.suffix == ".npy" else
         fit.init(0, [args.input], 0.0, mid=False))
    for step in range(args.rounds + 1):
        batch, (_, _, gap) = full_batch(fit, x, args.scope)
        loss, _ = fit.loss(x, 2)
        sys.stdout.write(f"step={step}; pair,active={fit.stats}; scope={gap:.8g}; "
                         f"loss={loss:.7g}; rows={len(fit.active)}\n")
        sys.stdout.flush()
        strict = not batch and max(fit.stats) <= 1e-12
        if strict or step == args.rounds:
            if args.dump is not None:
                np.save(args.dump, x)
            if strict and args.out is not None:
                fit.save(args.out, x)
            return
        fit.active.update(batch)
        fit.prepare()
        res: Result = minimize(fit.loss, x, args=(2,), method="L-BFGS-B", jac=True,
                               options={"maxiter": args.iterations, "gtol": 1e-13,
                                        "ftol": 1e-16})
        x = np.asarray(res.x, dtype=np.float64)


if __name__ == "__main__":
    main()
