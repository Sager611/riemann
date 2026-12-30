"""Falsification attempt without any equivariance: rounded-up conflicts on regular orbits."""

from orbit import P, axes, colorable, extra, np


def test(r: float, n: int) -> None:
    reps = axes(r) + extra(r, n)
    v = (np.eye(4) - 0.25) * 2 / np.sqrt(3)
    reps.extend([(0.526 * v[0], -0.2), (0.526 * v[0], 0.2)])
    x = np.array([np.r_[p[perm], t] for p, t in reps for perm in P])
    x = np.unique(np.rint(x * 1.0e9), axis=0) * 1.0e-9
    assert len(x) <= 3000
    q = (x * x).sum(1)
    assert q.max() < r + 1e-8
    assert (q[:, None] + r - 2 * np.sqrt(r) * x[:, :4] @ v.T).max() <= 1 + 1e-8
    d = q[:, None] + q - 2 * x @ x.T
    z = np.rint((d + 1e-7) * 10**14).astype(np.int64)
    del d
    w = []
    ans = colorable(z, 1000, 15000, w)
    print(r, n, len(x), ans, flush=True)
    if ans[0] == "U":
        raise RuntimeError("inspect before acceptance")


if __name__ == "__main__":
    for r in (1 / 3, 0.34, 0.35, 0.355):
        for n in (2, 3, 4):
            test(r, n)
