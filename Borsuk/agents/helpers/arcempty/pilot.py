"""Five-first maximin pilot; run from repo root with NumPy and SciPy."""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path
from typing import Final

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import Bounds, LinearConstraint, minimize

A = NDArray[np.float64]
ROOT: Final = Path(__file__).parent
G: Final = .37
T: Final = .9999
TAU: Final = 2 * np.pi
SHAPES: Final = ("third", "extreme", "equilateral")


def contacts(shape: str) -> tuple[float, A]:
    r = 1 / 3 if shape == "third" else .322
    cosine = 1 - .5 / r if shape == "extreme" else -.5
    sine = np.sqrt(1 - cosine**2)
    return r, np.sqrt(r) * np.array([[1., 0, 0, 0], [cosine, sine, 0, 0],
                                     [cosine, -sine, 0, 0]])


class Cell:
    def __init__(self, shape: str, n: int, movable: bool) -> None:
        self.r, self.c = contacts(shape)
        self.n, self.m = n, 4 * n
        self.high = np.arange(n)
        self.low = np.arange(n, self.m)
        self.keep = np.setdiff1d(np.arange(4 * self.m), 4 * self.high + 3)
        self.bearings = np.arange(n) * TAU / n
        self.movable = movable
        self.angles = n - 1 if movable else 0
        self.size = self.keep.size + self.angles + 1
        self.i, self.j = np.asarray(list(combinations(range(self.m + 3), 2))[:-3]).T
        mask = self.i < self.m
        self.i, self.j = self.i[mask], self.j[mask]
        self.pi = np.arange(self.i.size)
        self.pj = self.pi[self.j < self.m]
        self.li = np.repeat(self.high, 3)
        self.owner = np.tile(np.arange(3), n)
        self.ownervec = self.c[self.owner, None, :2] - self.c[
            (self.owner[:, None] + np.array([1, 2])) % 3, :2
        ]
        self.nr = self.i.size + 3 * n + 2 * self.m + 6 * n
        self.goal = np.zeros(self.size)
        self.goal[-1] = -1
        self.height = np.r_[np.ones(n), -np.ones(3 * n)]
        lo = np.full(self.size, -.58)
        hi = np.full(self.size, .58)
        lo[2:3*n:3] = 0
        if movable:
            lo[-self.angles-1:-1] = 0
            hi[-self.angles-1:-1] = TAU
        lo[-1], hi[-1] = -2, 1
        self.bounds = Bounds(lo, hi)
        self.gap = np.zeros((n, self.size))
        if movable:
            self.gap[:-1, -self.angles-1:-1] += np.eye(n - 1)
            self.gap[1:, -self.angles-1:-1] -= np.eye(n - 1)

    def decode(self, z: A) -> tuple[A, A]:
        angle = np.r_[0., z[-self.angles-1:-1]] if self.movable else self.bearings
        p = np.zeros((self.m, 4))
        p.ravel()[self.keep] = z[:self.keep.size]
        h = p[:self.n, 2].copy()
        p[:self.n, 2] = h * np.cos(angle)
        p[:self.n, 3] = h * np.sin(angle)
        return p, angle

    def residual(self, z: A, jac: bool = False) -> A:
        p, angle = self.decode(z)
        q = np.vstack((p, self.c))
        dif = q[self.i] - q[self.j]
        edge = p[self.li] - p[self.low]
        norm = np.einsum("ij,ij->i", p, p)
        height2 = np.einsum("ij,ij->i", p[:, 2:], p[:, 2:])
        if not jac:
            return np.r_[1 - np.einsum("ij,ij->i", dif, dif),
                         np.einsum("ij,ij->i", edge, edge) - T*T,
                         self.r - norm, self.height * (height2 - G*G),
                         np.einsum("ijk,ik->ij", self.ownervec, p[self.low, :2]).ravel()
                         ] - z[-1]
        dc = np.zeros((self.nr, self.m, 4))
        dc[self.pi, self.i, :] = -2 * dif
        dc[self.pj, self.j[self.pj], :] = 2 * dif[self.pj]
        a = self.i.size
        rows = a + np.arange(3*self.n)
        dc[rows, self.li, :] = 2 * edge
        dc[rows, self.low, :] = -2 * edge
        rows = a + 3*self.n + np.arange(self.m)
        dc[rows, np.arange(self.m), :] = -2 * p
        dc[rows + self.m, np.arange(self.m), 2:] = 2 * self.height[:, None] * p[:, 2:]
        a += 3*self.n + 2*self.m
        dc[a + np.arange(6*self.n), np.repeat(self.low, 2), :2] = self.ownervec.reshape(-1, 2)
        out = -np.ones((self.nr, self.size))
        out[:, :self.keep.size] = dc.reshape(self.nr, -1)[:, self.keep]
        out[:, 2:3*self.n:3] = dc[:, :self.n, 2] * np.cos(angle) + dc[:, :self.n, 3] * np.sin(angle)
        if self.movable:
            out[:, -self.angles-1:-1] = (-dc[:, 1:self.n, 2] * p[1:self.n, 3]
                                       + dc[:, 1:self.n, 3] * p[1:self.n, 2])
        return out

    def start(self, rng: np.random.Generator, trial: int) -> A:
        angle = self.bearings.copy()
        if self.movable and trial % 2:
            if self.n == 5:
                angle = np.cumsum(np.r_[0., np.deg2rad(rng.permutation([88, 88, 88, 48, 48])[:-1])])
            else:
                angle[1:] += rng.uniform(-.10, .10, self.n-1)
        p = np.zeros((self.m, 4))
        owner_angle = np.arctan2(self.c[self.owner, 1], self.c[self.owner, 0])
        jitter = rng.uniform(-.23, .23, 3*self.n) if trial else 0.
        bearing = owner_angle + jitter
        low_angle = angle[self.li] + np.pi + (rng.normal(0., .20, 3*self.n) if trial else 0.)
        x = rng.uniform(.38, .50, 3*self.n) if trial else .49
        h = rng.uniform(.25, .36, 3*self.n) if trial else .30
        p[:self.n, :2] = rng.normal(0., .07, (self.n, 2)) if trial else 0.
        p[:self.n, 2] = rng.uniform(.43, .56, self.n) if trial else min(np.sqrt(self.r)-.001, .555)
        p[self.low, 0], p[self.low, 1] = x * np.cos(bearing), x * np.sin(bearing)
        p[self.low, 2], p[self.low, 3] = h * np.cos(low_angle), h * np.sin(low_angle)
        return np.r_[p.ravel()[self.keep], angle[1:] if self.movable else [], -.2]

    def solve(self, rng: np.random.Generator, trial: int) -> tuple[float, A, int]:
        eq = [{"type": "ineq", "fun": self.residual, "jac": lambda z: self.residual(z, True)}]
        gap_bound = np.pi/2 - 2e-6 if self.n >= 5 else np.pi - 2e-6
        if self.movable:
            offset = np.r_[np.zeros(self.n - 1), TAU]
            eq.append(LinearConstraint(self.gap, 2e-6 - offset, gap_bound - offset))
        opt = minimize(lambda z: -z[-1], self.start(rng, trial), jac=lambda _: self.goal,
                       bounds=self.bounds, constraints=eq, method="SLSQP",
                       options={"maxiter": 190, "ftol": 2e-11})
        p, angle = self.decode(opt.x)
        gaps = np.diff(np.r_[angle, TAU])
        raw = self.residual(opt.x) + opt.x[-1]
        score = float(raw.min())
        if self.movable and (gaps.min() <= 0 or gaps.max() >= gap_bound + 1e-6):
            score = -np.inf
        return score, p, int(opt.status)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=8)
    parser.add_argument("--counts", type=int, nargs="+", default=[5, 1, 2, 3, 4])
    args = parser.parse_args()
    rng = np.random.default_rng(20270101)
    extra = False
    for n in args.counts + ([6, 7, 8] if args.counts == [5, 1, 2, 3, 4] else []):
        if n > 5 and not extra:
            break
        for shape in SHAPES:
            best = 0.
            path = ROOT / f"{shape}-{n}.json"
            for trial in range(args.trials):
                cell = Cell(shape, n, movable=n >= 3 and trial >= 3)
                score, p, status = cell.solve(rng, trial)
                print(f"{shape:12s} n={n} try={trial+1} {'free' if cell.movable else 'even'} "
                      f"slack={score:+.9f} status={status}", flush=True)
                if score > best:
                    best = score
                    angles = np.rad2deg(np.mod(np.arctan2(p[:n, 3], p[:n, 2]), TAU))
                    path.write_text(json.dumps({"shape": shape, "n": n, "slack": score,
                                                "angles": angles.tolist(),
                                                "points": p.round(12).tolist()}) + "\n")
                if n == 5 and score > 1e-8:
                    extra = True


if __name__ == "__main__":
    main()
