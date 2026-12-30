"""Transfer the stronger triangle control to four and five true sites."""

import numpy as np
from scipy.spatial.distance import pdist

from fit import free, lengths
from seed import BASE, GR, A, crux


def previous() -> A:
    z = np.load(BASE / "cex4" / "aws" / "cb_r333_f_best.npy", allow_pickle=False)
    assert z.shape == (48, 4)
    d = np.linalg.norm(z[:3, None] - z[None, :3], axis=2)
    assert np.abs(d - (1 - np.eye(3))).max() < 1.0e-6
    target = np.array(crux(4)[:3], float)
    rot = np.linalg.svd(z[:3].T @ target)
    return z @ (rot.U @ rot.Vh)


def split(k: int) -> A:
    x = np.array(crux(k)[:k], float)
    y = previous()[3:, :]
    return np.vstack((x, y))


if __name__ == "__main__":
    for k in (4, 5):
        x = split(k)
        q, y = free(lengths(np.rint(x * GR).astype(np.int64)))
        print(
            k,
            x[:k].round(9).tolist(),
            np.sqrt(q) / GR,
            pdist(x).max(),
            np.linalg.norm(x, axis=1).max(),
            flush=True,
        )
