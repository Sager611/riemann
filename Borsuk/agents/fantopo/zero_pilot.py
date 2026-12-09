"""Untrusted numerical pilot for zeros of the star support differences."""

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import root

Vec = NDArray[np.float64]
P = np.eye(5) - np.ones((5, 5)) / 5
basis = np.linalg.qr(P[:, :4])[0]
R = np.sqrt((4 - np.sqrt(6)) / 5)
star = np.array([-(P[0] + P[i]) / np.sqrt(1.2) for i in (1, 2, 3)]) @ basis
anchors = (
    R
    * np.array(
        [
            -P[4] / np.sqrt(0.8),
            -P[1] / np.sqrt(0.8),
            *((P[i] + P[4]) / np.sqrt(1.2) for i in range(4)),
        ]
    )
    @ basis
)
axis = (np.array([1, -1, -1, -1, 2]) / np.sqrt(8)) @ basis
shift = 0.08
rho = 0.377


def h(q: Vec, hand: int) -> Vec:
    scalar = q[0] * star[:, :1] - star[:, 1:] @ q[1:, None]
    vec = (
        q[0] * star[:, 1:]
        + star[:, :1] * q[None, 1:]
        + hand * np.cross(q[1:], star[:, 1:])
    )
    dirs = np.hstack((scalar, vec))
    projection = dirs @ anchors.T
    plane = dirs @ axis * shift
    return np.maximum(projection.max(axis=1), rho + plane) - np.maximum(
        (-projection).max(axis=1), rho - plane
    )


def f(q: Vec, hand: int) -> Vec:
    return np.append(h(q, hand), q @ q - 1)


def main() -> None:
    rng = np.random.default_rng(13)
    for hand in (1, -1):
        zeros: list[Vec] = []
        for v in rng.normal(size=(100, 4)):
            sol = root(f, v / np.linalg.norm(v), args=(hand,))
            x = sol.x
            if np.linalg.norm(sol.fun) > 1e-8:
                continue
            if x[0] < 0:
                x = -x
            if all(np.linalg.norm(x - z) > 1e-5 for z in zeros):
                zeros.append(x)
        print(hand, len(zeros), np.asarray(zeros).round(7))


if __name__ == "__main__":
    main()
