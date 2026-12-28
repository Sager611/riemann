"""Warm width continuation in each of two transport gauges, resumable per centre."""

import json
import sys
import time

import numpy as np
from design import Tube, fit
from points import ROOT, A


def best(tag: str) -> tuple[int, A]:
    data = json.loads((ROOT / "cert" / f"{tag}.json").read_text())
    return data[2], np.array(data[7]) / 1e5


def run(tag: str) -> None:
    log = ROOT / "results" / f"{tag}.json"
    if log.exists():
        return
    start = time.process_time()
    trials = []
    original, _ = best(tag)
    for mode in (1, 0):
        current = max(original, best(tag)[0])
        state = best(tag)[1]
        bad = 0
        high = 0
        while bad < 6:
            if high and high - current <= max(100, current // 18):
                break
            width = (current + high) // 2 if high else 2 * current
            tube = Tube(tag, width, mode)
            ok, vec, d = fit(tube, state, 12)
            if ok:
                current = width
                state = vec
            else:
                high = width
                bad += 1
            trials.append(
                [mode, width, ok, round(d, 7), tube.count, round(time.process_time() - start, 3)]
            )
            print(tag, *trials[-1], flush=True)
    log.parent.mkdir(exist_ok=True)
    log.write_text(json.dumps(trials) + "\n")


if __name__ == "__main__":
    for tag in sys.argv[1:] or [f.stem for f in sorted((ROOT / "cert").glob("*.json"))]:
        run(tag)
