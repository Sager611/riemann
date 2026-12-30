"""Previous sample archive: x in grid units 10^-7; contacts from exact rational Gram."""

import gzip
import json
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukcomplete45"
FILES = sorted((OLD / "data").glob("*.gz"))
WORK = ROOT / "work"
WORK.mkdir(exist_ok=True)
M = 10**7
IntArray = NDArray[np.int64]
A = NDArray[np.float64]
if not __debug__:
    raise RuntimeError("use assertions")


def read(file: Path) -> tuple[IntArray, IntArray]:
    a = json.loads(gzip.decompress(file.read_bytes()))
    x = np.array(a[6], dtype=np.int64)
    w = np.array(a[5], dtype=np.int64)
    assert x.shape == (a[4], 4) and x.min() > -M and x.max() < M
    k = len(w)
    assert k in (4, 5) and w.shape == (k, k - 1)
    w = np.pad(w, ((0, 0), (0, 5 - k)))
    assert np.abs(w).max() < 10**13
    for i in range(k):
        assert (
            sum((int(t) * 10**6 - int(b)) ** 2 for t, b in zip(x[i], w[i], strict=True))
            <= (20 * 10**6) ** 2
        )
    return x, w
