"""Uniform neighbourhood of every listed witness configuration, by contraction."""

import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

import numpy as np

from audit_rules import apex
from core import ROOT, M


def check(file: Path) -> tuple[Q, Q, Q]:
    a, b, t, w, x, _ = json.loads(file.read_text())
    r = Q(a, b)
    assert Q(".25") <= r < Q(".3721")
    assert all(sum(z * z for z in row) <= M * M * r for row in x)
    h = apex(np.array(w, dtype=np.int64))
    e = Q(".020")
    lam = Q(39, 100) / (Q(39, 100) + e)
    assert Q(t, 10000) / lam < Q(".9998")
    assert h < lam**2 * (1 - Q(".61") - e) ** 2, (file, h)
    return r, h, Q(t, 10000) / lam


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    data = [check(f) for f in (ROOT / "cert").glob("*.json")]
    print(
        len(data),
        float(max(r for r, h, q in data)),
        (1 + isqrt(max(int(h * 10**14) for r, h, q in data))) / 10**7,
        max(q for r, h, q in data),
    )
