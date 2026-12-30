"""Calibrate exact UNSAT endpoints using separated radial samples."""

import json
import subprocess as sp
import sys

import numpy as np

from core import DATA, ROOT, WORK, IntArray, M
from sample import Sample, hardest, read

sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from independent import KISSAT, lower
from solve import colorable, distances

SUB = ROOT / "bounds"


def select(x: IntArray, n: int) -> IntArray:
    # Deterministic farthest insertion.
    ids = [0]
    norm = (x * x).sum(1)
    score = np.full(len(x), 4 * M * M, np.int64)
    for _ in range(1, n):
        j = ids[-1]
        score = np.minimum(score, norm + norm[j] - 2 * (x @ x[j]))
        ids.append(int(score.argmax()))
    return np.array(ids, dtype=np.int64)


def second(x: IntArray, t: int) -> None:
    cnf = WORK / "subset.cnf"
    try:
        lower(x, t, cnf)
        res = sp.run([KISSAT, "-q", cnf], capture_output=True, timeout=45)
        assert res.returncode == 20 and b"UNSATISFIABLE" in res.stdout
    finally:
        cnf.unlink(missing_ok=True)


def calibrate(s: Sample, n: int = 448) -> None:
    path = SUB / (s.name + ".json")
    if path.exists():
        return
    ids = select(s.x, n)
    z = s.x[ids]
    d = distances(z)
    top = 0
    for t in (785, 800, 815, 830, 845, 860, 875, 890):
        result = colorable(d, t, 1500)
        if result[0] != "U":
            break
        top = t
    if not top:
        for t in (770, 755, 740, 725):
            if colorable(d, t, 3000)[0] == "U":
                top = t
                break
    assert top
    second(z, top)
    print(s.name, n, top, flush=True)
    path.write_text(json.dumps([n, top, ids.tolist()], separators=(",", ":")) + "\n")


if __name__ == "__main__":
    SUB.mkdir(exist_ok=True)
    if len(sys.argv) > 1:
        for name in sys.argv[1:]:
            calibrate(read(DATA / (name + ".gz")))
    else:
        for v in sorted(hardest().values(), key=lambda s: -s.high):
            calibrate(v)
