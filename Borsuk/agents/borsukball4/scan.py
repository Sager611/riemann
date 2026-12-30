"""Calibrated distances on exact subgraphs. Cached separately for resumption."""

import gzip
import json
from pathlib import Path
import subprocess
import sys
from time import process_time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "borsukcell5"))
from independent import upper
from solve import colorable, distances

from family import KINDS, ROOT, RS, IntArray
from generate import stencil

N = 1536
OUT = ROOT / "results"


def paint(x: IntArray, seed: int) -> tuple[int, str]:
    raw = f"{len(x)} {seed} 1.0\n" + "".join(" ".join(map(str, row)) + "\n" for row in x)
    ans = subprocess.run([ROOT / "paint"], input=raw, text=True, capture_output=True, check=True)
    n, t, lab = ans.stdout.splitlines()[-1].split()
    assert int(n) == len(x)
    upper(x, lab, int(t))
    return int(t), lab


def measure(i: int, k: int) -> None:
    start = process_time()
    file = OUT / f"{i}-{k}.gz"
    if file.exists():
        return
    raw, kind = RS[i], KINDS[k]
    basis, x = stencil(raw, kind)
    d = distances(x[:N])
    tests = []
    best, label = paint(x, 141)
    lo, hi = 890, min(1080, best)
    lab = label[:N]

    def decision(t: int) -> str:
        nonlocal lab, hi
        w = []
        res = colorable(d, t, 3500, w)
        tests.append([t, *res])
        if res[0] == "S" and t < hi:
            lab = "".join(map(str, w))
            hi = t
            upper(x[:N], lab, hi)
        return res[0]

    hard = decision(1000)
    if hard == "U":
        lo = 1000
    else:
        first = paint(x[:N], 211)
        if first[0] < hi:
            hi, lab = first
        for val in range(hi - 3, 860, -5):
            if decision(val) == "U":
                lo = val
                break
        if hi - lo > 1:
            decision(lo + 1)
    assert any(t == lo and w == "U" for t, w, *_ in tests)
    arr = [raw, kind, basis, x.tolist(), best, label, lo, hi, lab, tests]
    file.write_bytes(gzip.compress(json.dumps(arr, separators=(",", ":")).encode(), mtime=0))
    print(raw, kind, lo, hi, best, round(process_time() - start, 2), flush=True)
    if hard == "U":
        raise RuntimeError("stop: unit obstruction")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    if len(sys.argv) > 1:
        measure(int(sys.argv[1]), int(sys.argv[2]))
    else:
        for i in [2, 3, 1, 4, 0]:
            for k in range(6):
                subprocess.run([sys.executable, "-B", __file__, str(i), str(k)], check=True)
