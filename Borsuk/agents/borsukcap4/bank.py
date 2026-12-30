"""Audit 21 rational adversarial configurations, including complete frame sets."""

import json
from fractions import Fraction as Q
from itertools import product

from cycles import solve
from exact import ROOT, dot
from finite import check, fit
from rings import admissible, inputs


def verify_modes():
    both = [1, -1]
    expected = {
        "tilt1-2": [(0, 1), (1, 1)],
        "tilt-1-2": [(0, 1), (-1, 1)],
        "tilt1-4": list(product((0, 1), both)),
        "tilt-1-4": list(product((0, -1), both)),
        "ten-0": list(product(range(5), both)),
        "ten-1": list(product(range(0, -5, -1), both)),
        "full-1": list(product((0, -5, -6, -7, -8), both)),
        "eighteen": list(product(range(-4, 5), both)),
    }
    for name, modes in expected.items():
        doc = json.loads((ROOT / (name + ".json")).read_text())
        assert sorted(map(tuple, doc[0])) == sorted(modes)
        assert len(doc[3]) == len(modes) and all(len(row) == 5 for row in doc[3])


def run():
    verify_modes()
    rows = {}
    high = Q(0)
    for name, p, x in inputs():
        assert name not in rows and 6 <= len(x) <= 40
        assert admissible(p, x) and min(solve(p)) > 0
        assert len(set(x)) == len(x)
        assert all(z[-1] == 0 and dot(z, z) == dot(p[0], p[0]) for z in p)
        assert Q(".31675") < dot(p[0], p[0]) < Q(".363")
        ans = fit(p, x, Q(".95"), list(product((0, 5, 6, 7, 8), (60, -60))))
        assert ans, name
        (tilt, s, bias), _ = ans
        top = check(p, x, Q(".95"), tilt, Q(s, 100), bias)
        high = max(high, top)
        rows[name] = [tilt, s, bias]
        print(name, len(x), tilt, s, round(float(top), 8))
    assert len(rows) == 21
    out = ROOT / "bank.json"
    if out.exists():
        assert rows == json.loads(out.read_text())
    else:
        out.write_text(json.dumps(rows, separators=(",", ":")) + "\n")
    print(len(rows), "verified. max D²", round(float(high), 9))


if __name__ == "__main__":
    run()
