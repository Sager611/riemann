"""Input validation, seam slack and negative controls."""

import numpy as np
from obstruct import ROOT, SCALE, verify
from paint import I64

if not __debug__:
    raise RuntimeError("run with assertions")


def robust(x: I64, r: int) -> None:
    verify(x, 3)
    q = (x * x).sum(1)
    assert 10**7 * int(q.max()) <= (r * 10000 - 5) * SCALE**2
    assert int((q[:, None] + SCALE * np.abs(x[:, :3])).max()) <= 749999 * SCALE**2 // 10**6


def main() -> None:
    x = np.loadtxt(ROOT / "unit-3.txt", dtype=np.int64)
    robust(x, 366)
    for name in ("outside radius", "outside axial cut", "smaller ball"):
        y = x.copy()
        if name == "outside radius":
            y[0] = [0, 0, 0, 6100000]
        if name == "outside axial cut":
            y[0] = [5100000, 0, 0, 0]
        try:
            robust(y, 365 if name == "smaller ball" else 366)
        except AssertionError:
            print(name, "rejected")
            continue
        raise RuntimeError("mutation accepted")


if __name__ == "__main__":
    main()
