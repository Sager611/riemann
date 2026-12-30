"""Multilevel free five-colouring and exact integer receipts."""

import gzip
import json
import os
import subprocess as sp
import sys
import time
from math import isqrt
from pathlib import Path

from core import DATA, KINDS, ROOT, WORK, IntArray, M, generate, radius
from lower import clique
from variants import grid


def trial(
    raw: Path, n: int, seed: int, t: int, ini: Path | None, label: Path, phase: int, steps: int
) -> int:
    proc = sp.run(
        [
            ROOT / "level",
            raw,
            str(n),
            str(seed),
            str(t / 10000),
            str(steps),
            ini or "-",
            label,
            "-",
            "1",
            str(phase),
            str(min(n, 12000)),
        ],
        capture_output=True,
        text=True,
    )
    if proc.returncode == 6:
        return 10**8
    proc.check_returncode()
    return int(proc.stdout.split("gap=")[1])


def free(raw: Path, levels: list[int], seed: int) -> str:
    best = 9400
    prev: Path | None = None
    for n in levels:
        win = WORK / f"{n}.col"
        cand = WORK / "partial"
        t = best if prev is None else best + 90
        good, bad = 10001, 8000
        for k in range(10):
            base = win if good <= 10000 else prev
            gap = trial(
                raw, n, seed + 7 * k, t, base, cand, seed % 120, 9000 if n < 3000 else 12000
            )
            if not gap:
                cand.replace(win)
                good = t
            else:
                bad = t
            if good > 10000:
                if t >= 9999:
                    break
                t = min(9999, t + 130)
            elif bad == 8000:
                t = good - 130
            elif good - bad >= 14:
                t = (good + bad) // 2
            else:
                break
        if good > 10000:
            raise ValueError((n, "no colour"))
        best = good
        prev = win
    assert prev is not None
    return prev.read_text().strip()


def diameters(x: IntArray, labels: list[str]) -> list[list[int]]:
    (WORK / "lattice").write_text(
        str(len(x)) + "\n" + "".join(" ".join(map(str, row)) + "\n" for row in x)
    )
    (WORK / "labels").write_text("\n".join(labels) + "\n")
    ans = sp.run(
        [ROOT / "diam", WORK / "lattice", WORK / "labels"],
        capture_output=True,
        text=True,
        check=True,
    )
    out = [list(map(int, z.split())) for z in ans.stdout.splitlines()]
    assert len(out) == len(labels)
    return out


def timing() -> float:
    return time.process_time() + os.times().children_user + os.times().children_system


def measure(i: int, j: int, seed: int, mode: int, n: int) -> None:
    key = f"{i}-{j}-{seed}-{mode}-{n}"
    file = DATA / f"{key}.gz"
    if file.exists():
        return
    start = timing()
    _, y, W, info = generate(i, j, seed, mode, n)
    # Impose all-pairs check first, then numerical optimization.
    labs = free(WORK / "raw", [1024, 3072, 8192] + ([n] if n > 8192 else []), seed)
    result = diameters(y, [labs])[0]
    lower, idx = clique(y[:1536], 72)
    receipt = [i, j, seed, mode, n, W, y.tolist(), list(info), labs, result, lower, idx]
    tmp = WORK / "out.gz"
    tmp.write_bytes(
        gzip.compress(json.dumps(receipt, separators=(",", ":")).encode(), compresslevel=2, mtime=0)
    )
    tmp.replace(file)
    print(
        key,
        float(radius(i, j)),
        KINDS[j],
        isqrt(lower) / M,
        (isqrt(result[0]) + 1) / M,
        round(timing() - start, 3),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    if len(sys.argv) > 1:
        measure(*map(int, sys.argv[1:]))
    else:
        for seed, mode in [(37, 0), (313, 2), (757, 3)]:
            for i, j in grid():
                measure(i, j, seed, mode, 8192)
