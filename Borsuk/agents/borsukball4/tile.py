"""Candidate synthesis: robust affine point supports, full-sector optimization."""

import json
import sys
import numpy as np
from fan import ROOT, A, Fan, improve


def write(d: float, e: float, t: A) -> float:
    body = Fan(d, e)
    v = body.test(t, 3.0e-6)
    if v >= 0.99979:
        return v
    corners = []
    for kind, *p in body.recipes:
        y = np.rint(np.array(p) * 1e7).astype(int).tolist()
        corners.append([kind, *y])
    cells = [round(d * 1e7), round(e * 1e7), np.rint(t * 1e7).astype(int).tolist(), corners]
    (ROOT / f"tile-{round(d * 1e7)}.json").write_text(
        json.dumps(cells, separators=(",", ":")) + "\n"
    )
    return v


def pilot(raw: str) -> None:
    d = float(raw)
    lo, hi = 0, 120
    v, t = improve(d, 0.0, 40)
    print(raw, "zero", round(v, 8), flush=True)
    if v >= 0.99978:
        return
    while hi - lo > 1:
        test = (lo + hi) // 2
        e = test / 10000
        val, t2 = improve(d, e, 45)
        if val < 0.99977:
            t = t2
            lo = test
        else:
            hi = test
    v = write(d, lo / 10000, t)
    print(raw, "width", lo / 10000, "score", round(v, 8), flush=True)


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        pilot(raw)
