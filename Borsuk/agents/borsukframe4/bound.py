"""One exact lower bound on every centred chord row via a finite integer graph."""

import json
import subprocess
import sys
from fractions import Fraction as Q
from time import monotonic

import numpy as np
from paint import ROOT, RS, SCALE, sample

sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from independent import KISSAT, lower
from solve import colorable, distances


def record(kind: str, k: int, i: int) -> list | dict:
    name = f"{kind}{k}-{i}"
    temp = ROOT / (name + ".json")
    if temp.exists():
        return json.loads(temp.read_text())
    return json.loads((ROOT / "records.json").read_text())[name]


def pointset(k: int, i: int, n: int) -> np.ndarray:
    p = np.vstack((np.eye(4)[:k], -np.eye(4)[:k])) / 2
    x = sample(p, RS[i], n)
    r = Q([".31", ".322", "1/3", ".345", ".355", ".366"][i])
    # Integer distances in units 10^-7. Check ball and 2k lens cuts.
    assert len(x) == n and np.abs(x).max() < SCALE
    q = (x * x).sum(1)
    assert int(q.max()) <= r * SCALE**2
    assert (q[:, None] + SCALE * np.abs(x[:, :k])).max() <= 3 * SCALE**2 // 4
    return x


def test(k: int, i: int) -> None:
    start = monotonic()
    t0 = record("c", k, i)["centre"][1][0]
    x = pointset(k, i, 1200)
    d = distances(x)
    trials = []
    for t in range(t0 - 5, t0 - 71, -5):
        val, *_ = colorable(d, t, 4500)
        trials.append((t, val))
        if val == "U":
            break
    assert trials[-1][-1] == "U"
    print(k, i, trials, round(monotonic() - start, 1), flush=True)
    (ROOT / f"b{k}-{i}.json").write_text(json.dumps(trials) + "\n")


def replay(k: int, i: int) -> None:
    x = pointset(k, i, 1200)
    t, v = record("b", k, i)[-1]
    assert v == "U"
    cnf = ROOT / "graph.cnf"
    try:
        e = lower(x, t, cnf)
        z = subprocess.run([KISSAT, "-q", cnf], capture_output=True, timeout=60)
        assert z.returncode == 20 and b"UNSATISFIABLE" in z.stdout
        print(k, i, t, e, "UNSAT", flush=True)
    finally:
        cnf.unlink(missing_ok=True)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        k, i = map(int, sys.argv[2:])
        (test if sys.argv[1] == "run" else replay)(k, i)
    else:
        for i in [5, 0, 2, 1, 3, 4]:
            for k in (3, 2, 1):
                if sys.argv[1] == "run" and (ROOT / f"b{k}-{i}.json").exists():
                    continue
                subprocess.run(
                    [sys.executable, "-B", __file__, sys.argv[1], str(k), str(i)], check=True
                )
