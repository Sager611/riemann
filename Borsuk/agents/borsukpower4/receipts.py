"""Compressed grid receipts for all controls; independently replay upper and lower bounds."""

import gzip
import json
import sys
from math import isqrt

import numpy as np

from circuits import audit
from controls import ABL, closed, contact, unsat
from fit import lengths, top
from seed import BANK, BASE, ROOT

LOG = ROOT / "ledger.jsonl.gz"


def collect():
    with gzip.open(LOG, "wt", compresslevel=7) as f:
        for path in sorted(BANK.glob("*.json")):
            payload = [path.stem] + [
                json.loads((d / path.name).read_text()) for d in (BANK, ROOT / "results", ABL)
            ]
            f.write(json.dumps(payload, separators=(",", ":")) + "\n")


def checkcase(x, w, q):
    assert x.ndim == 2 and x.shape[1] == 4 and np.max(np.abs(x)) < 640000000
    d = lengths(x)
    assert closed(x, d, w) == q
    a, b = np.where(np.triu(d >= q, 1))
    assert unsat(len(d), list(zip(a.tolist(), b.tolist(), strict=True)))


def replay():
    groups = {}
    stresses = json.loads((ROOT / "circuits.json").read_text())
    lines = ["key\tk\tr\tfixed\toffsets\tcentred\taffine\tinfeasible-labels"]
    count = 0
    with gzip.open(LOG, "rt") as f:
        for line in f:
            name, (k, r, points), (q, y, best, _, _act, stress), (b, u, v, summary) = json.loads(
                line
            )
            for i, s in enumerate(stress):
                weight, code = audit(points, s)
                assert [code, s, weight] == stresses[f"{name}:{i}"]
                count += 1
            x = np.array(points, np.int64)
            checkcase(x, np.array(v, np.int64), q)
            d = lengths(x)
            assert q == best == top(d, np.array(y)) == summary[-1]
            b = np.array(b, np.int64)
            u = np.array(u, np.int64)
            assert np.all(u[:, 4] == 0) and np.array_equal(b[:, :4], contact(x, k)[:, :4])
            assert summary[:3] == [closed(x, d, w) for w in [contact(x, k), b, u]]
            key = k if 0.314 < r < 0.366 else -k
            groups.setdefault(key, []).append(summary)
            lines.append(
                "\t".join(map(str, [name, k, r, *[isqrt(val) + 1 for val in summary], len(stress)]))
            )
    assert len(lines) == 708 and count == 41
    for k, data in groups.items():
        a = np.array(data, np.int64)
        print(
            k,
            len(data),
            "upper maxima",
            [isqrt(q) + 1 for q in a.max(0).tolist()],
            "matches",
            (a == a[:, 3, None]).sum(0).tolist(),
            flush=True,
        )
    file = ROOT / "TABLE.tsv"
    payload = "\n".join(lines) + "\n"
    if file.exists():
        assert file.read_text() == payload
    else:
        file.write_text(payload)


def games():
    for path in sorted((ROOT / "games").glob("*.json")):
        (_k, q, high, points, y, v), history, library = json.loads(path.read_text())
        assert len(history) == len(library) == 36
        x = np.array(points, np.int64)
        assert q == high and top(lengths(x), np.array(y)) == q
        checkcase(x, np.array(v, np.int64), q)
        assert all(entry[0] == entry[1] for entry in history)
        print(path.stem, "peak", isqrt(q) + 1)
    for path in sorted((ROOT / "active").glob("*.json")):
        file = BASE / "borsukcomplete45" / "data" / (path.stem + ".gz")
        z = np.array(json.loads(gzip.decompress(file.read_bytes()))[6], np.int64) * 100
        assert np.abs(z).max() < 640000000
        for ids, lo, hi, h, result, v, bad in json.loads(path.read_text()):
            x = z[ids]
            assert lo == hi
            checkcase(x, np.array(v, np.int64), lo)
        print(path.stem, len(ids), "final", isqrt(lo) + 1)


if __name__ == "__main__":
    if "--create" in sys.argv:
        collect()
    replay()
    games()
