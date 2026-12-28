"""Additional lower limits for noncentral frames, on the same direction set."""

import json
import subprocess
import sys
from fractions import Fraction as Q

import numpy as np
from bound import colorable, distances, record
from frames import sites
from paint import I64, ROOT, RS, SCALE, sample


def sample_for(k: int, i: int, name: str) -> I64:
    z = np.array(record("c", k, i)[name][0])
    p = sites(z, k)
    x = sample(p, RS[i], 1200)
    # The unrounded sample can be certified at a nearby rational frame.
    y = np.rint(sites(z * (1 - 1e-6), k) * SCALE).astype(np.int64)
    r = Q([".31", ".322", "1/3", ".345", ".355", ".366"][i])
    assert np.abs(x).max() < SCALE and np.abs(y).max() < SCALE
    assert (y[:k] - y[k:] == np.eye(4, dtype=np.int64)[:k] * SCALE).all()
    assert ((y[:k] + y[k:]).diagonal() == 0).all()
    for a in [x, y]:
        assert int((a * a).sum(1).max()) <= r * SCALE**2
        assert int(((a[:, None] - y) ** 2).sum(2).max()) <= SCALE**2
    return x


def estimate(k: int, i: int) -> None:
    c = record("c", k, i)
    out = {}
    for name in ("outer", "random", "tabu", "volume"):
        if not any(c[name][0]):
            continue
        x = sample_for(k, i, name)
        d = distances(x)
        t0 = c[name][1][0]
        for t in range(t0 - 25, t0 - 121, -15):
            if colorable(d, t, 1500)[0] == "U":
                out[name] = t
                break
        assert name in out
    (ROOT / f"a{k}-{i}.json").write_text(json.dumps(out) + "\n")
    print(k, i, out, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        estimate(int(sys.argv[1]), int(sys.argv[2]))
    else:
        for i in [5, 0, 2, 1, 3, 4]:
            for k in (3, 2, 1):
                if not (ROOT / f"a{k}-{i}.json").exists():
                    subprocess.run([sys.executable, "-B", __file__, str(k), str(i)], check=True)
