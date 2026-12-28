"""Falsification at the exact overlap of the H4 and H3P families."""

import json
from time import monotonic

import numpy as np
from hybrid import Case, rows, score
from paint import ROOT, RS


def overlap(n: int, i: int) -> Case:
    # Regular or regular up to one short pair. The two lighter sites
    # (if present) are perpendicular to the heavy triple's differences.
    tag = "short1" if n == 5 else "regular"
    p = rows(n, RS[i], np.random.default_rng(4110 + n + 6 * i))[tag]
    assert np.abs((p[1:3] - p[0]) @ p[3]).max() < 1e-8
    return (p, p[:4], np.empty((0, 4)), 0.0)


def review(n: int, i: int) -> None:
    start = monotonic()
    path = ROOT / f"h{n}-{i}.json"
    data = json.loads(path.read_text())
    c = overlap(n, i)
    t = score(c, RS[i], 5000, [141, 211])
    print(n, i, "overlap", t, flush=True)
    records = {"overlap": t}
    for name in ["H3P", "H4", "all", "H3B", "H2B", "H1BB"]:
        if name not in data:
            continue
        row = data[name][0]
        if max(row[0], t if name in ("H3P", "H4") else 0) + 24 > 990:
            continue
        a, b, u, B = row[3]
        candidate = (np.array(a), np.array(b), np.array(u), B)
        best = c if name in ("H3P", "H4") and row[0] < t else candidate
        large = score(best, RS[i], 16000, [141, 211])
        records[name] = large
        print(n, i, name, row[0], large, round(monotonic() - start, 1), flush=True)
    (ROOT / f"d{n}-{i}.json").write_text(json.dumps(records) + "\n")


if __name__ == "__main__":
    for i in [5, 4, 0, 1, 2, 3]:
        for n in (4, 5):
            if not (ROOT / f"d{n}-{i}.json").exists():
                review(n, i)
