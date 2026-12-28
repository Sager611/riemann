"""Count models, not proofs. The width envelope is deliberately favourable."""

import json
import sys
from time import process_time

import numpy as np
from points import ROOT, A
from volume import R_BINS, W_BINS, bins, integrate


def optimistic(r: A) -> A:
    # Step majorant of measured widths by radius band, always round upward.
    return np.choose(
        np.searchsorted(R_BINS[1:], r), [0.002, 0.002, 0.0035, 0.005, 0.013, 0.013, 0.020, 0.020]
    )


def run() -> None:
    output = ROOT / "volume.json"
    result = json.loads(output.read_text()) if output.exists() else []
    for trial in range(len(result), 8):
        start = process_time()
        blocks = []
        full = 0.0
        for j in range(16):
            vals, vol = integrate(2**16, 1000 + trial * 16 + j)
            r, _, m, w = vals[:, :4].T
            wt = w / 16
            h = optimistic(r)
            # Counts never include the symmetry factor twice.
            blocks.append(
                np.stack(
                    [
                        bins(vals, x)
                        for x in (
                            np.ones_like(w),
                            wt,
                            wt * (m < 0.04),
                            wt / 120 / (2 * h) ** 10,
                            wt * (m < 0.01),
                        )
                    ]
                )
            )
            full += vol / 16
        totals = np.sum(blocks, axis=0)
        result.append([full, totals.tolist()])
        output.write_text(json.dumps(result, separators=(",", ":")) + "\n")
        print(
            trial,
            totals[0].sum(),
            totals[1].sum(),
            full - totals[1].sum(),
            round(process_time() - start, 2),
            flush=True,
        )


def summarize() -> None:
    data = json.loads((ROOT / "volume.json").read_text())
    t = np.array([v[1] for v in data])
    v = t[:, 1]

    def row(y: A) -> None:
        print(" ".join(f"{x:.4g}" for x in y))

    for k in (0, 1):
        vv = v.sum(axis=k + 1)
        low = t[:, 2].mean(0).sum(axis=k)
        total = vv.mean(0)
        scaled = t[:, 3].mean(0).sum(axis=k)
        print("axis", k, "vol, standard error, lower-m fraction, .020, .004, stratified")
        for line in (
            total,
            vv.std(axis=0, ddof=1) / np.sqrt(len(data)),
            low / total,
            total / 120 / 0.04**10,
            total / 120 / 0.008**10,
            scaled,
        ):
            row(line)
    print("main", v.sum(axis=(1, 2)).mean(), v.sum(axis=(1, 2)).std(ddof=1) / np.sqrt(len(data)))
    for threshold in (0.0, 0.01, 0.05, 0.1, 0.15, 0.175, 0.19):
        keep = W_BINS[:-1] >= threshold
        vol = v[:, :, keep].sum(axis=(1, 2)).mean()
        print(
            threshold,
            vol,
            vol / 120 / 0.04**10,
            vol / 120 / 0.008**10,
            t[:, 3, :, keep].sum() / len(data),
        )


if __name__ == "__main__":
    if "--run" in sys.argv:
        run()
    summarize()
