"""Grow a hard active set from the actual full completion archive."""

import gzip
import json
import subprocess as sp
from math import isqrt

import numpy as np

from fit import free, integer, lengths
from game import diagram
from seed import BASE, GR, ROOT, nn

BASELINE = BASE / "borsukcomplete45"
GROW = ROOT / "active"


def select():
    entries = {4: [], 5: []}
    for path in sorted((BASELINE / "best").glob("*.json")):
        m, s = json.loads(path.read_text())
        k = 4 if int(path.stem.split("-")[1]) < 6 else 5
        entries[k].append((s[0][0], path.stem, m[0], k))
    for k in (4, 5):
        yield from sorted(entries[k], reverse=True)[:4]


def fit(name: str, w: list[list[int]], k: int) -> None:
    data = json.loads(gzip.decompress((BASELINE / "data" / (name + ".gz")).read_bytes()))
    x = np.array(data[6], np.int64) * 100
    n = len(x)
    assert np.abs(x).max() < 640000000
    ids = nn(x / GR, 24, k).tolist()
    proc = sp.Popen([ROOT / "counter"], stdin=sp.PIPE, stdout=sp.PIPE, text=True)
    assert proc.stdin is not None and proc.stdout is not None
    proc.stdin.write(str(n) + "\n")
    np.savetxt(proc.stdin, x, fmt="%d")
    h = integer(np.array(w, float))
    rec = []
    for it in range(12):
        np.savetxt(proc.stdin, h, fmt="%d")
        proc.stdin.flush()
        result = list(map(int, proc.stdout.readline().split()))
        old = len(ids)
        for i in range(5):
            best, u, v = result[3 * i : 3 * i + 3]
            if best > 0:
                for j in (u, v):
                    if j not in ids and len(ids) < 80:
                        ids.append(j)
        X = x[ids]
        d = lengths(X)
        q, y = free(d)
        t, a, stress = diagram(X, d, q, y, 17 + it * 100)
        rec.append([ids.copy(), q, t, h.tolist(), result, a.tolist(), len(stress)])
        h = a
        if t >= 0.95**2 * GR**2 or old == len(ids) or len(ids) >= 80:
            break
    proc.stdin.close()
    assert proc.wait() == 0
    print(
        name, k, len(ids), len(rec), isqrt(q), isqrt(t), isqrt(max(rec[0][4][::3])) + 1, flush=True
    )
    (GROW / (name + ".json")).write_text(json.dumps(rec, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    GROW.mkdir(exist_ok=True)
    for _, name, w, k in select():
        fit(name, w, k)
