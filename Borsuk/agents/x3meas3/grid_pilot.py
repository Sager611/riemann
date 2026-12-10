"""Fixed-size numerical pilot, not a certificate; solve on the weakest angular grid."""

# ruff: noqa: INP001
from itertools import combinations
from sys import stdout

import numpy as np
import numpy.typing as npt
from scipy.optimize import least_squares

Array = npt.NDArray[np.float64]
Index = npt.NDArray[np.int_]
T2 = 0.999**2
PRINT_TOL = -1e-8


def _rays(theta: Array) -> Array:
    return np.column_stack((np.cos(theta), np.sin(theta)))


def trial(size: int, seed: int) -> None:  # noqa: PLR0915
    """Require every cross angle at least 120° to be far."""
    theta = np.arange(size) * (2 * np.pi / size)
    r = 773 / 2500
    g = np.arccos(1 / (2 * r) - 1)
    bearings = np.array([0.5 * np.pi - g, 0.5 * np.pi + g, 1.5 * np.pi])
    contacts = np.sqrt(r) * _rays(bearings)
    contact_xy = np.column_stack((contacts, np.zeros((3, 2))))
    unit = np.tile(_rays(theta), (2, 1))
    owners: Index = np.repeat(np.arange(2), size)
    indices: Index = np.array(list(combinations(range(2 * size + 3), 2)))
    a, b = indices.T
    cross = (a < size) & (b >= size) & (b < 2 * size)
    angle = np.minimum((b - a) % size, (a - b) % size)
    far_idx = np.flatnonzero(cross & (angle >= size // 3))
    row = np.arange(2 * size)
    v = 6 * size

    def geometry(data: Array) -> tuple[Array, Array, Array]:
        x = data.reshape(-1, 3)
        pts = np.concatenate((np.c_[x[:, :2], x[:, 2, None] * unit], contact_xy))
        own = x[:, :2] @ contacts.T
        dist = pts[a] - pts[b]
        return pts, own, dist

    def residuals(data: Array) -> Array:
        pts, own, dist = geometry(data)
        ds = np.einsum("ij,ij->i", dist, dist)
        patches = pts[: 2 * size]
        return np.minimum(0, np.r_[1 - ds, ds[far_idx] - T2,
                                   r - np.einsum("ij,ij->i", patches, patches),
                                   (own[row, owners, None] - own).ravel()])

    def jacobian(data: Array) -> Array:
        pts, _, dist = geometry(data)
        jac = np.zeros((a.size, v))
        for who, sign in ((a, -2), (b, 2)):
            rr = np.flatnonzero(who < 2 * size)
            ii = who[rr]
            jac[rr, 3 * ii] = sign * dist[rr, 0]
            jac[rr, 3 * ii + 1] = sign * dist[rr, 1]
            jac[rr, 3 * ii + 2] = sign * np.einsum("ij,ij->i", dist[rr, 2:], unit[ii])
        ball = np.zeros((2 * size, v))
        ball[row, 3 * row] = -2 * pts[:2 * size, 0]
        ball[row, 3 * row + 1] = -2 * pts[:2 * size, 1]
        ball[row, 3 * row + 2] = -2 * np.einsum("ij,ij->i", pts[:2 * size, 2:], unit)
        own = np.zeros((6 * size, v))
        diff = (contacts[owners, None, :] - contacts[None, :, :]).reshape(-1, 2)
        own_r = np.arange(6 * size)
        own[own_r, 3 * np.repeat(row, 3)] = diff[:, 0]
        own[own_r, 3 * np.repeat(row, 3) + 1] = diff[:, 1]
        out = np.vstack((jac, -jac[far_idx], ball, own))
        out[residuals(data) >= 0] = 0
        return out

    rng = np.random.default_rng(seed)
    y = .08 + .12 * np.tile(np.cos(3 * theta), 2) * np.where(owners == 0, 1, -1)
    initial = np.c_[np.where(owners == 0, .43, -.43), y, np.full(2 * size, .26)]
    initial += rng.normal(0, 0.01, initial.shape)
    low = np.tile(np.array([-.53, -.53, .25]), 2 * size)
    hi = np.tile(np.array([.53, .53, .55]), 2 * size)
    fit = least_squares(residuals, np.clip(initial.ravel(), low + 1e-6, hi - 1e-6),
                        jac=jacobian, bounds=(low, hi), max_nfev=140, ftol=1e-10,
                        tr_solver="lsmr")
    violation = residuals(fit.x)
    maximum, total = -violation.min(), np.linalg.norm(violation)
    stdout.write(f"N={size} max violation {maximum:.6g} l2 {total:.6g}\n")
    if violation.min() >= PRINT_TOL:
        stdout.write(np.array2string(fit.x.reshape(-1, 3), precision=10) + "\n")
    stdout.flush()


def main() -> None:
    """Try the two predefined grid sizes."""
    trial(12, 31)
    trial(24, 31)


if __name__ == "__main__":
    main()
