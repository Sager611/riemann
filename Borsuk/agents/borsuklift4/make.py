"""Compress floating proposals. Only the exact downstream comparisons count."""

import json

import numpy as np

from exact import S, check, decode
from search import ROOT, WORK


def unit(x):
    k = int(np.abs(x).argmax())
    r = np.linalg.norm(x)
    return np.rint(S * np.delete(x, k) / (r + abs(x[k]))).astype(int).tolist() + [
        k,
        1 if x[k] > 0 else -1,
    ]


def pack(data):
    x = data["x"]
    r = np.sqrt(data["r"])
    p = data["p"]
    w = data["w"]
    unitpairs = "q" in data and data["q"] == 1.0
    pairs = []
    for u, v in zip(x[::2], x[1::2], strict=True):
        if unitpairs:
            row = np.rint(S * (u + v) / 2).astype(int).tolist() + unit(u - v)
        else:
            row = np.rint(S * np.r_[u, v]).astype(int).tolist()
        pairs.append(row)
    return [
        int(round(r * S)),
        [unit(q) for q in p],
        pairs,
        data["modes"].tolist(),
        data["ids"].tolist(),
        np.rint(S * w).astype(int).tolist(),
    ]


if __name__ == "__main__":
    path = ROOT / "tests.json"
    tests = json.loads(path.read_text()) if path.exists() else {}
    for f in sorted(WORK.glob("best-*.npz")):
        row = pack(np.load(f))
        check(decode(row))
        tests[f.stem[5:]] = row
    path.write_text(json.dumps(tests, separators=(",", ":")) + "\n")
