"""One discrete contact-direction tilt. No extra continuous parameters."""

import json
import subprocess as sp
import sys
from math import isqrt
from pathlib import Path

import numpy as np

from assess import L, text
from cloud import FILES, ROOT, IntArray, M, read

OUT = ROOT / "tilt"


def masks(x: IntArray, w: IntArray, rows: dict[str, list[int]]) -> list[IntArray]:
    out = []
    for name, row in rows.items():
        slope, *params = row
        bias = np.array(params[:5], np.int64)
        tilt = params[5]
        assert len(w) == 4 and abs(tilt) <= 4 and (name == "tilted" or tilt == 0)
        assert abs(slope) <= 2 * L and np.abs(bias).max() <= 5 * 10**14
        assert np.max(np.abs(w)) <= L
        scores = x @ w.T
        fifth = 2 * slope * x[:, 3] + 2 * bias[4]
        if tilt:
            fifth += (1 if tilt > 0 else -1) * scores[:, abs(tilt) - 1]
        y = np.c_[2 * (scores + bias[:4]), fifth]
        inc = y >= y.max(1)[:, None] - 2 * 10**8
        out.append(inc @ np.array([1, 2, 4, 8, 16], np.int64))
    return out


def run(f: Path) -> None:
    if int(f.stem.split("-")[1]) >= 6:
        return
    out = OUT / (f.stem + ".json")
    if out.exists():
        return
    x, p = read(f)
    w = np.rint(p / 1e5).astype(np.int64)
    assert np.abs(p - 10**5 * w).max() <= 50000
    prefix = f"{len(x)} {len(w)}\n" + text(w) + text(x)
    a = sp.run([ROOT / "cap", "tilt"], input=prefix, capture_output=True, text=True, check=True)
    rows = {line.split()[0]: list(map(int, line.split()[1:])) for line in a.stdout.splitlines()}
    raw = str(len(x)) + "\n" + text(x) + "".join(text(z) for z in masks(x, w, rows))
    b = sp.run([ROOT / "within"], input=raw, capture_output=True, text=True, check=True)
    val = [list(map(int, q.split())) for q in b.stdout.splitlines()]
    assert len(val) == 2
    out.write_text(json.dumps([rows, val], separators=(",", ":")) + "\n")
    print(f.stem, *[(isqrt(r[0]) + 1) / M for r in val], rows["tilted"][6], flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for f in [FILES[0].parent / (s + ".gz") for s in sys.argv[1:]] or FILES:
        run(f)
