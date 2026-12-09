"""One numerical pilot; proof checks rational lines separately."""

from typing import TypeAlias

import numpy as np
from numpy.typing import NDArray
from replay import p, require
from scipy.linalg import helmert
from scipy.optimize import least_squares

Arr: TypeAlias = NDArray[np.float64]
NUM = 14
DEN = 10**8


def main() -> None:
    """Fit one nearby orbit, then round endpoints for exact verification."""
    base = p._core_boxes(p._surds())
    rows = [tuple(map(int, row.split())) for row in p.ROWS.splitlines()]
    reps = [p._line_contact(base[x], j, ep) for x, j, *ep in rows]
    targets = np.array([x for x, _j, *_ep in rows])
    labs = np.array([j for _x, j, *_ep in rows])
    basis = helmert(8)
    start = np.array([[float((a + b) / 2) for a, b in pt] for pt in reps])
    core = np.array([[float((a + b) / 2) for a, b in pt] for pt in base])
    core[:, :8] -= 1 / 8
    dcore = core.copy()
    dcore[:, :8] /= np.sqrt(2)
    source = np.concatenate(
        (start[:, :8] @ basis.T / np.sqrt(2), start[:, -1:]), axis=1
    )
    a = np.concatenate(
        (core[targets, :8] @ basis.T / np.sqrt(2), core[targets, -1:]), axis=1
    )
    rots = np.array(
        [np.arange(8), p.TURN, np.array(p.TURN)[list(p.TURN)], np.argsort(p.TURN)]
    )
    orbit_labs = np.array([np.argsort(r)[labs] for r in rots]).ravel()
    orbit_tar = np.array([targets + k for k in range(4)]).ravel()
    ii, jj = np.triu_indices(4 * NUM, 1)
    noncontact = np.arange(16)[None, :] != orbit_tar[:, None]
    core_labs = np.array([*range(8), *p.LABELS, *p.LABELS])
    pair_cap = np.where(orbit_labs[:, None] == core_labs[None, :], 0.9399, 0.99998)
    label_pair = np.arange(8)[None, :] != orbit_labs[:, None]
    which = np.arange(len(orbit_labs))

    def orbit(u: Arr) -> Arr:
        vec = u.reshape(NUM, 8) - a
        y = a + vec / np.linalg.norm(vec, axis=1)[:, None]
        p0 = np.sqrt(2) * (y[:, :7] @ basis)
        return np.concatenate(
            [
                np.column_stack((p0[:, r], (-1) ** k * y[:, -1]))
                for k, r in enumerate(rots)
            ]
        )

    def losses(u: Arr) -> Arr:
        pts = orbit(u)
        phys = pts.copy()
        phys[:, :8] /= np.sqrt(2)
        d = ((phys[ii] - phys[jj]) ** 2).sum(axis=1)
        dc = ((phys[:, None, :] - dcore[None, :, :]) ** 2).sum(axis=2)
        val = pts[:, :8] - pts[which, orbit_labs][:, None] + 1e-5
        return np.maximum(
            np.concatenate(
                (
                    d - 0.9399,
                    (dc - pair_cap)[noncontact],
                    val[label_pair],
                    np.abs(pts[:, -1]) - 0.49999,
                )
            ),
            0,
        )

    initial = orbit(source.ravel())
    ds = initial - core[orbit_tar]
    squared = 0.5 * (ds[:, :8] ** 2).sum(axis=1) + ds[:, -1] ** 2
    require(bool(np.allclose(squared, 1, rtol=0, atol=1e-12)), "wrong inverse map")
    print(f"initial max penalty {np.max(losses(source.ravel())):.8g}")
    opt = least_squares(
        losses, source.ravel(), max_nfev=160, gtol=1e-10, ftol=1e-11, xtol=1e-12
    )
    error = float(np.max(np.abs(opt.fun)))
    print(f"evaluations {opt.nfev}; max penalty {error:.8g}")
    if error > 1e-6:
        return
    y = orbit(opt.x)[:NUM]
    y[:, :8] += 1 / 8
    v = np.column_stack((np.eye(8)[labs], np.zeros(NUM)))
    z = np.rint(DEN * (v + (1 + 1e-6) * (y - v))).astype(int)
    z[:, 0] += DEN - z[:, :8].sum(axis=1)
    for x, j, zz in zip(targets, labs, z, strict=True):
        print(x, j, *zz)


if __name__ == "__main__":
    main()
