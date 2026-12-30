"""Fresh continuation; no fitting on the extension."""

import gzip
import json
from math import isqrt

import numpy as np

from core import ROOT, WORK, M, generate
from map import diameters, timing
from rigid import certify
from rules import encode, linear, vor
from sample import known, read

HOLD = ROOT / "holdout"


def run(path) -> None:
    s = read(path)
    out = HOLD / (s.name + ".gz")
    if out.exists():
        return
    start = timing()
    _, x, w, _ = generate(s.i, s.j, s.seed, s.mode, s.n + 2048)
    assert w == s.basis and np.array_equal(x[: s.n], s.x)
    name = s.name + ".json"
    opt = json.loads((ROOT / "sites" / name).read_text())[0]
    scores = json.loads((ROOT / "best" / name).read_text())[0]
    labels = [vor(x, opt)]
    for k, data in enumerate(scores):
        y = np.array(data, np.int64)
        if k:
            try:
                certify(x, y)
            except AssertionError:
                print("check tie:", s.name, k, flush=True)
        labels.append(linear(x, y))
    values = diameters(x, [encode(a) for a in labels])
    row = [x[s.n :].tolist(), values]
    tmp = WORK / "fresh.gz"
    tmp.write_bytes(gzip.compress(json.dumps(row, separators=(",", ":")).encode(), mtime=0))
    tmp.replace(out)
    print(s.name, *[(isqrt(v[0]) + 1) / M for v in values], round(timing() - start, 3), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    HOLD.mkdir(exist_ok=True)
    for f in known():
        run(f)
