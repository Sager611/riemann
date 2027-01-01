"""48 fixed-word R_n searches. Coordinates use radians; all bounds use squared distances."""
from __future__ import annotations

import json
from dataclasses import dataclass
from math import acos, pi
from pathlib import Path
from time import monotonic

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Array = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
W = np.deg2rad(120.04)
TURN = 2 * pi
BUF = 3e-8
T = .9999
ANCHORS = [(0.322, 0.300, True), (0.322, 0.300, False), (1/3, 0.285, False)]
STYLES = ("endpoint", "snap20", "snap30", "snap40", "snap60", "endpoint", "snap30", "snap60")


@dataclass(frozen=True)
class SiteSet:
    n: int
    anchor: int
    word: str
    r: float
    g: float
    gaps: Array
    contacts: Array
    bounds: Array

    @classmethod
    def make(cls, n: int, anchor: int, word: str) -> SiteSet:
        r, g, extreme = ANCHORS[anchor]
        a = acos(1 - .5/r) if extreme else TURN/3
        gaps = np.array([a, a, TURN-2*a])
        b = np.array([0., a, 2*a])
        contacts = np.column_stack((np.sqrt(r)*np.cos(b), np.sqrt(r)*np.sin(b)))
        bounds = np.array([TURN*(j/n + k)/3 for j, omitted in enumerate(word)
                           for k in range(3) if k != int(omitted)]).repeat(2)
        return cls(n, anchor, word, r, g, gaps, contacts, bounds)

    def start(self, seed: int) -> Array:
        rng = np.random.default_rng(42_000 + 1000*self.anchor + 10*self.n + seed)
        starts = self.bounds.reshape(-1, 2)
        offsets = np.deg2rad([1., 119.]) + np.deg2rad(rng.normal(0., 4., starts.shape))
        style = STYLES[seed]
        if style.startswith("snap"):
            step = np.deg2rad(int(style[4:]))
            shift = rng.uniform(-step/2, step/2)
            rounded = np.rint((starts + offsets - shift)/step)*step + shift
            offsets = .20*offsets + .80*(rounded - starts)
        offsets = np.clip(offsets.ravel(), BUF, W-BUF)
        angles = self.bounds + offsets
        phase = rng.uniform(0., TURN)
        rotor = (1, 1, -1, 2, -2, 1, -1, 2)[seed]*angles + phase
        amp = rng.uniform(.10, .24)
        planar = amp*np.column_stack((np.cos(rotor), np.sin(rotor)))
        planar += rng.normal(0., (.04 if seed % 2 == 0 else .09), planar.shape)
        heights = rng.uniform(.44, .54, 4*self.n)
        return np.column_stack((planar, heights, offsets))

    def embed(self, z: Array) -> tuple[Array, Array]:
        a = z.reshape(-1, 4)
        angles = self.bounds + a[:, 3]
        dirs = np.column_stack((np.cos(angles), np.sin(angles)))
        return np.column_stack((a[:, :2], a[:, 2:3]*dirs)), dirs

    def geometry(self, x: Array) -> tuple[Array, Array, Array, Array]:
        norm = np.einsum("ij,ij->i", x, x)
        d2 = norm[:, None] + norm - 2*(x @ x.T)
        c2 = norm[:, None] + self.r - 2*(x[:, :2] @ self.contacts.T)
        delta = x[::2] - x[1::2]
        return norm, d2, c2, delta

    def loss(self, z: Array, target: float) -> tuple[float, Array]:
        x, dirs = self.embed(z)
        norm, d2, c2, delta = self.geometry(x)
        outside = np.maximum(0., norm - self.r + BUF)
        cross = np.maximum(0., d2 - 1 + BUF)
        contact = np.maximum(0., c2 - 1 + BUF)
        short = np.minimum(0., np.einsum("ij,ij->i", delta, delta) - target**2)
        grad = x*(outside + contact.sum(axis=1))[:, None]
        grad[:, :2] -= contact @ self.contacts
        grad += x*cross.sum(axis=1)[:, None] - cross @ x
        grad[::2] += delta*short[:, None]
        grad[1::2] -= delta*short[:, None]
        cost = .25*(outside @ outside + .5*np.einsum("ij,ij->", cross, cross)
                    + np.einsum("ij,ij->", contact, contact) + short @ short)
        result = np.column_stack((grad[:, :2], np.einsum("ij,ij->i", grad[:, 2:], dirs),
                                  x[:, 2]*grad[:, 3] - x[:, 3]*grad[:, 2]))
        return float(cost), result.ravel()

    def repair(self, z: Array) -> tuple[float, Array]:
        v = z.copy().reshape(-1, 4)
        v[:, 2] = np.maximum(v[:, 2], self.g+BUF)
        v[:, 3] = np.clip(v[:, 3], BUF, W-BUF)
        base = np.zeros_like(v)
        base[:, 2] = self.g + BUF
        base[:, 3] = v[:, 3]

        def check(w: Array) -> tuple[bool, float]:
            x, _ = self.embed(w)
            norm, d2, c2, delta = self.geometry(x)
            good = norm.max() <= self.r-BUF/2 and max(d2.max(), c2.max()) <= 1-BUF/2
            return bool(good), float(np.linalg.norm(delta, axis=1).min())

        good, score = check(v)
        if good:
            return score, v
        low, high = 0., 1.
        for _ in range(32):
            mid = (low+high)/2
            if check(base + mid*(v-base))[0]:
                low = mid
            else:
                high = mid
        w = base + low*(v-base)
        return check(w)[1], w

    def solve(self, seed: int, until: float) -> tuple[float, Array, list[float]]:
        z = self.start(seed)
        bounds = [(None, None), (None, None), (self.g+BUF, None), (BUF, W-BUF)]*(4*self.n)
        score, best = self.repair(z)
        upper, target = 1., T+1e-5
        reached: list[float] = []
        for iteration in range(7):
            if iteration and monotonic() >= until:
                break
            opt = minimize(self.loss, z.ravel(), args=(target,), jac=True, bounds=bounds,
                           method="L-BFGS-B", options={"maxiter": (530 if iteration == 0 else 240),
                           "maxcor": 24, "ftol": 1e-15, "gtol": 2e-10})
            z = opt.x.reshape(-1, 4)
            lower, feasible = self.repair(z)
            if lower > score:
                score, best = lower, feasible
            reached.append(lower)
            # Update heuristic search targets, never treat a miss as a bound.
            if lower < target-1e-6:
                upper = target
            target = (upper+score)/2
            if target - score < 1e-7:
                break
            if iteration == 0 and reached[0] < .985:
                z = best
        return score, best, reached

    def save(self, score: float, z: Array, seed: int) -> None:
        record = {"n": self.n, "anchor": self.anchor, "r": self.r, "g": self.g, "word": self.word,
                  "window_deg": 120.04, "target": T, "seed": seed, "score": score,
                  "gaps_rad": list(self.gaps), "contacts_xy": self.contacts.tolist(),
                  "columns": ["x", "y", "transverse_height", "absolute_bearing_rad"],
                  "site_order": "j ascending, kept k ascending, two sites per k",
                  "sites": np.column_stack((z[:, :3], self.bounds+z[:, 3])).tolist()}
        (ROOT / f"best_n{self.n}_a{self.anchor}.json").write_text(json.dumps(record, indent=2)+"\n")


def words(n: int) -> list[str]:
    return ["2"*n, "2"*n, "01"*(n//2), "012"*(n//3), "0011"*(n//4),
            "0"*(n//3)+"1"*(n//3)+"2"*(n//3),
            "0"*(n//2)+"1"*(n//2), "2201"*(n//4)]


def derivative_check() -> None:
    model = SiteSet.make(12, 0, words(12)[0])
    z = model.start(0).ravel()
    f, d = model.loss(z, T)
    rng = np.random.default_rng(1)
    for _ in range(3):
        v = rng.normal(size=z.shape)
        h = 2e-7
        numeric = (model.loss(z+h*v, T)[0]-model.loss(z-h*v, T)[0])/(2*h)
        if not np.isfinite(f) or not np.isclose(numeric, d@v, atol=1e-7, rtol=1e-6):
            raise ValueError(f"Gradient check failed: {numeric}, {d@v}")


def main() -> None:
    derivative_check()
    end = monotonic()+1560
    cells = [(n, a) for n in (12, 24) for a in range(len(ANCHORS))]
    best = dict.fromkeys(cells, -1.)
    with (ROOT / "starts.tsv").open("w", buffering=1) as log:
        print("n\tanchor\tseed\tomission\tinit\tbest_min\tsteps\tseconds", file=log)
        step = 0
        for seed in range(len(STYLES)):
            for n, a in cells:
                start = monotonic()
                budget = (end-start)/(48-step)
                model = SiteSet.make(n, a, words(n)[seed])
                length, z, reached = model.solve(seed, start+budget)
                if length > best[n, a]:
                    best[n, a] = length
                    model.save(length, z, seed)
                print(n, a, seed, model.word, STYLES[seed], f"{length:.12f}",
                      ",".join(f"{x:.12f}" for x in reached), f"{monotonic()-start:.2f}", sep="\t", file=log)
                step += 1


if __name__ == "__main__":
    main()
