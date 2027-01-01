"""Opposite phase grids for the seam and start obstruction at T=.9999."""
import argparse
import json
from itertools import product
from math import pi, sqrt
from pathlib import Path
from typing import Literal, TypeAlias, TypedDict, overload

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A: TypeAlias = NDArray[np.float64]
I: TypeAlias = NDArray[np.intp]
HERE = Path(__file__).resolve().parent
T = .9999
TAU = 2*pi
CELLS = (("extreme", .322, .300), ("equilateral", 1/3, .285))
# Radians for angles; squared units for ball, diameter, and long thresholds.
PAD = (.99996, 2e-6, 4e-6, 2e-6, 2e-6, 2e-6)
WEAK = (T, 0., 0., 0., 0., 0.)


class Candidate(TypedDict):
    seed: int
    weak_loss: float
    gaps: dict[str, float]
    owner: list[int]
    priority_matches: bool
    strict: bool
    sites: list[list[float]]


class Cell(TypedDict):
    frame: str
    r: float
    gate: float
    k: int
    restarts: int
    best: Candidate
    strict: Candidate | None


class Mesh:
    def __init__(self, r: float, g: float, k: int) -> None:
        self.r, self.g, self.k, self.n = r, g, k, 12*k
        c = 1 - 1/(2*r)
        v = sqrt(1-c*c)
        self.p = sqrt(r)*np.array([[1., 0.], [c, v], [c, -v]])
        self.i, self.j = np.triu_indices(self.n, 1)
        self.h = np.arange(self.n).reshape(-1, 6)
        self.special = self.h[:, 4:]
        self.base = np.repeat(np.arange(2*k)*pi/k, 6)
        self.ai = np.r_[self.h[:, :-1].ravel(), self.h[::2, [1, 2, 0]].ravel(),
                       self.h[1::2, [0, 5]].ravel()]
        self.acoef = np.r_[np.full(10*k, -1.), np.tile([-1., 1., 1.], k),
                          np.tile([1., -1.], k)]
        self.bi = np.r_[self.h[:, 1:].ravel(), self.h[::2, [1, 2, 5]].ravel(),
                       self.h[1::2, [0, 5]].ravel()]
        self.bcoef = np.r_[np.ones(10*k), np.tile([0., 0., -1.], k), np.zeros(2*k)]
        self.const = np.r_[np.zeros(10*k), np.tile([0., 0., TAU], k),
                          np.tile([0., TAU], k)]
        self.fixed_owner: I | None = None

    def init(self, seed: int, warm: A | None) -> A:
        rng = np.random.default_rng(seed)
        if warm is not None:
            return (warm + rng.normal(0, .003, warm.shape)).ravel()
        z = rng.normal(0, .17, (self.n, 4))
        z[:, 2] = rng.uniform(max(.36, self.g+.01), .53, self.n)
        z[1::2, :2] = -z[::2, :2] + rng.normal(0, .07, (self.n//2, 2))
        c = rng.integers(0, 3, 2*self.k)
        z[self.special.ravel(), :2] = (np.repeat(self.p[c], 2, axis=0)*.24
                                       + rng.normal(0, .09, (4*self.k, 2)))
        # Typical chain gaps, varied independently; both sides straddle each seam.
        shift = -(103 + rng.uniform(2, 32, 2*self.k))
        shift[1::2] = rng.uniform(1, 18, self.k)
        gaps = rng.uniform([84, 0, 77, 0, 111], [111, 32, 107, 17, 143], (2*self.k, 5))
        z[:, 3] = np.deg2rad(shift[:, None] + np.cumsum(
            np.column_stack((np.zeros(2*self.k), gaps)), axis=1)).ravel()
        return z.ravel()

    def from_six(self, six: A, choice: int) -> A:
        """Rotate whole existing pair chains to their nearest sampled phase."""
        bearing = np.mod(np.arctan2(six[:, :, 3], six[:, :, 2]), TAU)
        old_base = np.arange(6)*TAU/6
        order = np.mod(bearing-old_base[:, None], TAU)
        seam_at = (order[:, 1]+order[:, 2])/2
        old_seams = np.mod(old_base+seam_at, TAU)
        result = np.empty((self.n, 4))
        for j, phase in enumerate(self.base[::6]):
            candidates = old_base if j%2 else old_seams
            d = np.abs(np.mod(candidates-phase+pi, TAU)-pi)
            i = np.argsort(d)[choice if j%2 == 0 else 0]
            block = result[self.h[j]]
            block[:, :2] = six[i, :, :2]
            block[:, 2] = np.linalg.norm(six[i, :, 2:], axis=1)
            block[:, 3] = order[i] - (0. if j%2 else seam_at[i])
            result[self.h[j]] = block
        return result

    def data(self, z: A) -> tuple[A, A, A, A, A, A, A]:
        v = z.reshape(self.n, 4)
        angles = v[:, 3]+self.base
        dirs = np.column_stack((np.cos(angles), np.sin(angles)))
        X = np.column_stack((v[:, :2], dirs*v[:, 2:3]))
        d = X[self.i]-X[self.j]
        delta = X[::2]-X[1::2]
        norm = (X*X).sum(axis=1)
        score = X[:, :2]@self.p.T
        az = v[:, 3]
        order = self.const + self.acoef*az[self.ai] + self.bcoef*az[self.bi]
        return dirs, X, d, delta, norm, score, order

    @overload
    def loss(self, z: A, pad: tuple[float, ...], jac: Literal[True] = True) -> tuple[float, A]: ...

    @overload
    def loss(self, z: A, pad: tuple[float, ...], jac: Literal[False]) -> tuple[float, I]: ...

    def loss(self, z: A, pad: tuple[float, ...], jac: bool = True) -> tuple[float, A | I]:
        target, ball, diameter, owner_pad, angular, gate = pad
        dirs, X, d, delta, norm, score, order = self.data(z)
        v = z.reshape(self.n, 4)
        high = np.maximum(0., (d*d).sum(axis=1)-(1.-diameter))
        short = np.minimum(0., (delta*delta).sum(axis=1)-target**2)
        outside = np.maximum(0., norm-self.r+ball)
        contact = np.maximum(0., norm[:, None]+self.r-2*score-(1.-diameter))
        low = np.minimum(0., v[:, 2]-self.g-gate)
        angle = np.minimum(0., order-angular)
        tag_score = score[self.special]
        diff = np.maximum(0., tag_score[:, :, None, :]-tag_score[:, :, :, None]+owner_pad)
        diag = np.arange(3)
        diff[:, :, diag, diag] = 0.
        owner = ((diff**2).sum(axis=(1, 3)).argmin(axis=1)
                 if self.fixed_owner is None else self.fixed_owner)
        own = diff[np.arange(2*self.k), :, owner, :]
        cost = sum(float((q*q).sum()) for q in (high, short, outside, contact, low, angle, own))/4
        if not jac:
            return cost, owner
        dg = X*(outside+contact.sum(axis=1))[:, None]
        dg[:, :2] -= contact@self.p
        dg[self.special, :2] += .5*(own@self.p-own.sum(axis=2)[:, :, None]*self.p[owner, None])
        dg[::2] += short[:, None]*delta
        dg[1::2] -= short[:, None]*delta
        ij = high*d.T
        for t in range(4):
            dg[:, t] += (np.bincount(self.i, ij[t], minlength=self.n)
                         - np.bincount(self.j, ij[t], minlength=self.n))
        az = X[:, 2]*dg[:, 3]-X[:, 3]*dg[:, 2]
        az += .5*np.bincount(self.ai, angle*self.acoef, minlength=self.n)
        az += .5*np.bincount(self.bi, angle*self.bcoef, minlength=self.n)
        h = (dg[:, 2:]*dirs).sum(axis=1)+.5*low
        return cost, np.column_stack((dg[:, :2], h, az)).ravel()

    def measure(self, z: A, seed: int) -> Candidate:
        _, _, d, delta, norm, score, angle = self.data(z)
        loss, owner = self.loss(z, WEAK, False)
        chosen = score[self.special]
        slacks = chosen[np.arange(2*self.k), :, owner][:, :, None]-chosen
        slacks[np.arange(2*self.k), :, owner] = np.inf
        gap = {
            "long": float(np.linalg.norm(delta, axis=1).min()-T),
            "diameter": float(1-sqrt(max((d*d).sum(axis=1).max(),
                                        (norm[:, None]+self.r-2*score).max()))),
            "ball": float(self.r-norm.max()), "gate": float(z.reshape(-1, 4)[:, 2].min()-self.g),
            "owner": float(slacks.min()), "angle": float(angle.min()),
        }
        marks = score.argmax(axis=1)[self.special]
        same = bool(np.all(marks[:, 0] == marks[:, 1]))
        return dict(seed=seed, weak_loss=loss, gaps=gap, owner=owner.tolist(),
                    priority_matches=same, strict=bool(same and min(gap.values()) > 1e-10),
                    sites=z.reshape(-1, 4).tolist())

    def solve(self, z: A, pad: tuple[float, ...]) -> A:
        opt = {"maxiter": 1800, "maxcor": 24, "ftol": 1e-20, "gtol": 2e-10}
        return np.asarray(minimize(self.loss, z, args=(pad,), jac=True,
                                   method="L-BFGS-B", options=opt).x, dtype=np.float64)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--restarts", type=int, default=8)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        obj = Mesh(.322, .300, 3)
        z = obj.init(50, None)
        d = np.random.default_rng(16).normal(size=z.size)
        fun, grad = obj.loss(z, PAD)
        err = abs((obj.loss(z+1e-6*d, PAD)[0]-obj.loss(z-1e-6*d, PAD)[0])/2e-6-grad@d)
        assert err < 2e-7, (fun, err)
        print(f"gradient error {err:.3g}")
        return
    ref = HERE.parents[1]/"borsukchain4"/"six.tsv"
    prior = np.loadtxt(ref)[:, 1:].reshape(2, 6, 6, 4)*1e-11 if ref.is_file() else None
    if args.restarts < 1:
        parser.error("--restarts must be positive")
    results: list[Cell] = []
    for (frame, r, g), k in product(CELLS, (2, 3, 4)):
        obj = Mesh(r, g, k)
        best: Candidate | None = None
        strict: Candidate | None = None
        for i in range(args.restarts):
            seed = 1200 + 100*k + (1000 if frame == "equilateral" else 0) + i
            warm = obj.from_six(prior[int(frame == "equilateral")], i//2) if (
                prior is not None and i in (0, 2)) else None
            if warm is None and i in (5, 7) and best is not None:
                warm = np.array(best["sites"])
            z = obj.init(seed, warm)
            if i in (3, 6):
                obj.fixed_owner = obj.loss(z, WEAK, False)[1]
            z = obj.solve(z, PAD)
            obj.fixed_owner = None
            row = obj.measure(z, seed)
            if not row["strict"]:
                cleaned = obj.measure(obj.solve(z, WEAK), seed)
                if cleaned["weak_loss"] < row["weak_loss"] or cleaned["strict"]:
                    row = cleaned
            if best is None or row["weak_loss"] < best["weak_loss"]:
                best = row
            if row["strict"] and (strict is None or min(row["gaps"].values()) > min(strict["gaps"].values())):
                strict = row
            print(frame, k, seed, f"{row['weak_loss']:.8g}", "strict" if row["strict"] else "-",
                  f"{row['gaps']['long']+T:.10f}", flush=True)
        assert best is not None
        results.append(dict(frame=frame, r=r, gate=g, k=k, restarts=args.restarts, best=best, strict=strict))
        (HERE/"candidates.json").write_text(json.dumps(results, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
