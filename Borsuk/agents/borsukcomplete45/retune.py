"""One more tightening pass on outliers, with old feasible candidate retained."""

import json
from math import isqrt

import numpy as np

from benchmark import fanmatrix
from core import ROOT, WORK
from fit import optimize
from map import diameters, timing
from refine import OUT, zero_matrix
from rules import encode, integer, linear
from sample import Sample, known, read

DEST = ROOT / "best"


def run(s: Sample) -> None:
    file = DEST / (s.name + ".json")
    if file.exists():
        return
    start = timing()
    scores, values = json.loads((OUT / file.name).read_text())
    for k, target in enumerate((0.922, 0.922, 0.944)):
        if values[k][0] < (int(target * 1000) * 10000) ** 2:
            continue
        for trial in range(3):
            source = [[k, 1, 1], [k, 0, 2], [k, 1, 0]][k][trial]
            init = np.array(scores[source], float)
            init /= np.linalg.norm(init[:, :4], axis=1).mean()
            _, w = optimize(
                s,
                init,
                k > 0,
                80,
                0.900 if k != 2 else 0.922,
                zero=k == 2,
                rate=[0.024, 0.04, 0.055][trial],
            )
            candidate = (
                integer(w) if k == 0 else fanmatrix(s.x, w) if k == 1 else zero_matrix(s.x, w)
            )
            val = diameters(s.x, [encode(linear(s.x, candidate))])[0]
            if val[0] < values[k][0]:
                scores[k] = candidate.tolist()
                values[k] = val
            if values[k][0] < (int(target * 1000) * 10000) ** 2:
                break
    tmp = WORK / "retune"
    tmp.write_text(json.dumps([scores, values], separators=(",", ":")) + "\n")
    tmp.replace(file)
    print(
        s.name, *[(isqrt(r[0]) + 1) / 1e7 for r in values], round(timing() - start, 3), flush=True
    )


if __name__ == "__main__":
    DEST.mkdir(exist_ok=True)
    for path in known():
        run(read(path))
