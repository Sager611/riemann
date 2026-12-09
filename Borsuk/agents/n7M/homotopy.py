"""Threshold continuation on all 238 caps, numerical until exact replay."""

import argparse
from pathlib import Path

import numpy as np

from fit import ROOT, TARGET, Cut, Fit, Vec
from polish import linearize, step


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--checkpoint", type=Path, default=ROOT / "joint_free.npy")
    cli.add_argument("--levels", type=float, nargs="+")
    args = cli.parse_args()
    x: Vec = np.load(args.checkpoint)
    active: set[Cut] = set()
    for goal in args.levels or [max(TARGET, .717 - k*.0015) for k in range(18)]:
        fit = Fit("joint", True, goal - 3e-5)
        fit.active.update(active)
        fit.prepare()
        for k in range(7):
            tested, gap, _ = fit.separate(x, 800000, 8192)
            if tested >= 800000:
                return
            hs, js, pair, active_gap = linearize(fit, x, .0015)
            spill = max(gap, active_gap)
            print(f"threshold {goal:.7f} step {k}, pair={pair:.9g}, cut={spill:.9g}, LP rows={len(hs)}", flush=True)
            if pair < 2e-5 and spill < 3e-5:
                active = fit.active
                np.save(ROOT / "homotopy.npy", x)
                (ROOT / "homotopy_last.txt").write_text(f"{goal:.7f}\n", encoding="ascii")
                if goal == TARGET:
                    fit.save(ROOT / "homotopy_full.json", x)
                    return
                break
            if k == 6 or len(hs) > 2000:
                return
            dx = step(hs, js, .04)
            if dx is None:
                return
            x += dx


if __name__ == "__main__":
    main()