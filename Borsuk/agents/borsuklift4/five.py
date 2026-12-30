"""Cross-test the five-power rule and one discrete substitute normal."""

import json
import subprocess as sp
import sys
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path

import numpy as np

from exact import ROOT, Vec, scalar, sq
from repair import NULL, add, certify, propose

KKM = ROOT.parent / "open5" / "kkm"


def read(path: Path):
    d = json.loads(path.read_text())
    p, x, y = ([tuple(map(Q, v)) for v in d[k]] for k in ("contacts", "x", "y"))
    assert len(p) == len(x) == len(y) == 5 and all(len(v) == 4 for v in p + x + y)
    assert Q(d["T2"]) == 1 and all(sq(a, b) == 1 for a, b in zip(x, y, strict=True))
    assert all(sq(a, b) <= 1 for a, b in combinations(p + x + y, 2))
    offsets = list(map(Q, d["b"]))
    for i, edge in enumerate(zip(x, y, strict=True)):
        for pt in edge:
            scores = [scalar(pt, u) + b for u, b in zip(p, offsets, strict=True)]
            assert all(scores[i] > scores[j] for j in range(5) if i != j)
    return p, p + x + y


def variants(p: list[Vec]):
    for i in range(5):
        a = p[:i] + p[i + 1 :]
        yield [i, 0], a + [NULL]
    for i, j in product(range(5), repeat=2):
        a = p[:i] + p[i + 1 :]
        yield [i, -1 - j], a + [tuple(-t for t in p[j])]
    for i, j in product(range(5), repeat=2):
        a = p[:i] + p[i + 1 :]
        yield [i, 1 + j], a + [add(p[i], p[j], Q(1), Q(-1, 2))]


def main():
    out = {}
    files = sorted(KKM.glob("certx_pow*.json"))
    assert len(files) == 12
    res = sp.run(
        [sys.executable, KKM.parent / "kkm_verify.py", *files],
        text=True,
        capture_output=True,
        check=True,
    )
    assert "ALL VERIFIED" in res.stdout
    for f in files:
        p, x = read(f)
        z = np.array(x, float)
        for t in (Q(95, 100), Q(99, 100), Q(1)):
            a, b = np.array(
                [(i, j) for i, j in combinations(range(len(x)), 2) if sq(x[i], x[j]) >= t * t]
            ).T
            for desc, w in variants(p):
                bias = propose(z @ np.array(w, float).T, a, b)
                if bias is not None:
                    d = certify(x, w, bias)
                    if d < t * t:
                        out[f.stem] = [desc, bias, isqrt(d.numerator * 10**14 // d.denominator) + 1]
                        break
            if f.stem in out:
                break
        print(f.stem, out.get(f.stem), flush=True)
    path = ROOT / "five.json"
    if path.exists():
        assert out == json.loads(path.read_text())
    else:
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
