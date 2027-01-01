"""One weighted frame out of each independent block, inverse-probability corrected."""

from __future__ import annotations

import sys
import time

import numpy as np

from curve import (
    ROOT,
    WORK,
    A,
    frames,
    names,
    orbit,
    paired,
    points,
    repo,
    report,
    score,
    witness,
)
from model import supports


def choose(key: str, panel: A, N: int, seed: int) -> tuple[A, A]:
    rng = np.random.default_rng(seed)
    if key.startswith("sphere"):
        r = 1 / 3 if "pure" in key else (0.1 + 0.8 / np.sqrt(3)) ** 2
        w = score(panel, supports(0, r, panel))
    else:
        body = paired(next(repo.named({key})), 2048, 518500)
        v = panel.reshape(-1, 4)
        scores = np.empty(len(v))
        for i in range(0, len(v), 96):
            proj = body.x @ v[i : i + 96].T
            scores[i : i + 96] = 0.5 * (1 + proj.max(0) + proj.min(0))
        h = scores.reshape(-1, 5)
        w = np.clip(np.exp(20 * h.sum(1) + 40 * h.min(1) - 69), 0.05, 20)
    w = w.reshape(N, -1)
    prob = w / w.sum(1, keepdims=True)
    b = (prob.cumsum(1) < rng.random((N, 1))).sum(1)
    pick = np.arange(N) * w.shape[1] + b
    return panel[pick], 1 / (prob[np.arange(N), b] * w.shape[1])


def get(key: str, N: int, seed: int, limit: int) -> tuple[A, A, A, float]:
    file = WORK / f"curve{N}-{seed}-{key}-{limit}.npz"
    if file.exists():
        with np.load(file) as s:
            return s["p"], s["x"], s["w"], float(s["r"])
    p, inv = choose(key, frames(N * 24, seed), N, seed + 7)
    d = orbit(p, limit)
    x, r = points(key, p, d, seed)
    w = score(p, x[:, :5, 0]) * inv
    np.savez(file, x=x, p=p, w=w, r=r)
    return p, x, w, r


def process(tag: str, N: int, seed: int, start: int, stop: int, limit: int) -> None:
    t0 = time.monotonic()
    out = ROOT / f"{tag}.tsv"
    cols = ["key", "m", "N", "r", "ESS"] + [
        name + s
        for name in ("separate", "joint", "upper")
        for s in ("", "SE", "Odds", "OddsSE", "Gain", "Loss", "P0")
    ]
    out.write_text("\t".join(cols) + "\n")
    for key in names()[start:stop]:
        p, x, w, r = get(key, N, seed, limit)
        print(key, "built", round(time.monotonic() - t0, 1), flush=True)
        for m in (0, 10, 20, 40, 70):
            if m > limit:
                continue
            q = witness(key, p, x[:, : 5 + m], r, d=115, budget=30 if m > 0 else 8)
            np.savez_compressed(WORK / f"{tag}-{key}-{m}.npz", q=q)
            line = report(key, m, q, w, r)
            with out.open("a") as f:
                print(line, file=f, flush=True)
            print(
                m,
                *[line.split("\t")[k] for k in (5, 7, 12, 14, 19, 21)],
                round(time.monotonic() - t0, 1),
                flush=True,
            )


if __name__ == "__main__":
    process(sys.argv[1], *[int(v) for v in sys.argv[2:]])
