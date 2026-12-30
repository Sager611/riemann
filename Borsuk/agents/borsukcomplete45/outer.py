"""Candidate witnesses for a continuum certificate driven by the actual set."""

import json
import sys
import time

import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.spatial.distance import pdist

from core import DATA, ROOT, A, radius
from sample import Sample, known, read

DEST = ROOT / "outer"
K = 100000
PILOT = ["1-4-757-3-8192", "3-7-5353-3-16384", "0-13-37-0-8192", "2-4-313-2-16384"]


def one(
    s: Sample, c: int, T: float, trace: bool = False, score: A | None = None
) -> list[list[int]]:
    w = (
        np.array(json.loads((ROOT / "best" / (s.name + ".json")).read_text())[0][0], float)
        if score is None
        else score.copy()
    )
    w /= 1e7
    x = s.floats
    r = float(radius(s.i, s.j))
    start = x[np.array(list(map(int, s.labels))) == c].mean(0)
    A0 = np.vstack((np.eye(4), -np.eye(4)))
    planes = np.vstack((np.c_[A0, -np.ones(8) * 0.64], np.delete(w - w[c], c, axis=0))).tolist()
    assert np.max(np.array(planes)[:, :4] @ start + np.array(planes)[:, 4]) < 0
    cuts = []
    xx = (x * x).sum(1)
    for it in range(600):
        v = HalfspaceIntersection(np.array(planes), start).intersections
        ds = pdist(v, "sqeuclidean")
        i = ds.argmax()
        n = len(v)
        ii = int(np.floor((2 * n - 1 - np.sqrt((2 * n - 1) ** 2 - 8 * i)) / 2))
        j = i - (n * ii - (ii + 1) * ii // 2) + ii + 1
        val = ds[i]
        if trace and it % 50 == 0:
            print(c, it, n, np.sqrt(val), flush=True)
        if val < T * T - 1e-7:
            return cuts
        progress = False
        for p in (v[ii], v[j]):
            dist = xx - 2 * x @ p + p @ p
            a = int(dist.argmax())
            u = p - x[a]
            if p @ p - r > dist[a] - 1:
                a = -1
                u = p
            bound = r if a == -1 else 1.0
            if u @ u - bound <= 1e-8:
                continue
            u = u * np.sqrt(bound / (u @ u))
            coeff = np.rint(u * K).astype(np.int64)
            cuts.append([a, *coeff.tolist()])
            t = coeff / K
            planes.append([*(2 * t), float(-bound - t @ t - (0 if a == -1 else 2 * t @ x[a]))])
            progress = True
        if not progress:
            raise RuntimeError(("stuck", c, it, np.sqrt(val)))
    raise RuntimeError("iterations")


def make(s: Sample, T: float) -> None:
    begin = time.process_time()
    file = DEST / (s.name + ".json")
    if file.exists() and json.loads(file.read_text())[0] <= round(T * 10000):
        return
    rows = [one(s, c, T, len(sys.argv) > 1) for c in range(5)]
    print(s.name, T, [len(z) for z in rows], round(time.process_time() - begin, 3), flush=True)
    file.write_text(json.dumps([int(round(T * 10000)), rows], separators=(",", ":")) + "\n")


if __name__ == "__main__":
    DEST.mkdir(exist_ok=True)
    for path in [DATA / (s + ".gz") for s in sys.argv[1:]] or known():
        for goal in (0.9499, 0.96, 0.97, 0.98, 0.9998):
            try:
                make(read(path), goal)
                break
            except RuntimeError as err:
                print(path.stem, goal, err, flush=True)
        else:
            raise RuntimeError("no bound")
