"""One additional seam test at r=0.355, not a coverage argument."""

import numpy as np
from obstruct import ROOT, SCALE, colorable, dirs, distances, verify


def probe(k: int) -> None:
    x = dirs(1400, 2661).copy()
    margin = 0.395 - 1e-6
    level = 0.355 - 1e-6
    lock = np.zeros_like(x, dtype=bool)
    for _ in range(k):
        x = np.where(
            lock,
            x,
            np.sqrt((level - ((x * lock) ** 2).sum(1)) / ((x * ~lock) ** 2).sum(1))[:, None] * x,
        )
        lock[:, :k] |= np.abs(x[:, :k]) >= margin
        x[lock] = np.sign(x[lock]) * margin
    x = np.where(
        lock,
        x,
        np.sqrt((level - ((x * lock) ** 2).sum(1)) / ((x * ~lock) ** 2).sum(1))[:, None] * x,
    )
    y = np.unique(np.rint(SCALE * x).astype(np.int64), axis=0)
    verify(y, k)
    assert int((y * y).sum(1).max()) * 1000 <= 355 * SCALE**2
    v = colorable(distances(y), 1000, 15000)
    print(k, v, flush=True)
    if v[0] == "U":
        np.savetxt(ROOT / f"unit-{k}-355.txt", y, fmt="%d")


if __name__ == "__main__":
    for axes in (3, 2):
        probe(axes)
