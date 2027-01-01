"""Numerical R_n pilot. JSON angle lifts and gaps are in degrees."""
from __future__ import annotations

import argparse
import csv
import json
from itertools import combinations
from math import acos, cos, degrees, dist, hypot, radians, sin, sqrt
from pathlib import Path
from typing import TypedDict

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Array = NDArray[np.float64]
Word = tuple[int, ...]
Point = tuple[float, float, float, float]
ROOT = Path(__file__).resolve().parent
NS = (4, 6, 8, 12)
RG = ((.322, .30), (.3277, .30), (.3277, .29), (.331, .29), (.331, .285), (1/3, .285))
WIDTH = 120.04
SCALE = .45
BUFFER = 2.e-8
T = .9999


class Candidate(TypedDict):
    n: int
    r: float
    g: float
    omissions: Word | list[int]
    restart: int
    sites: list[list[float]]


def windows(word: Word) -> list[tuple[int, int, float]]:
    return [(j, k, 120*j/len(word)+120*k)
            for j, omit in enumerate(word) for k in range(3) if k != omit]


def gaps(r: float) -> tuple[float, float, float]:
    a = degrees(acos(1-.5/r))
    return a, a, 360-2*a


class Cell:
    def __init__(self, r: float, g: float, word: Word) -> None:
        self.g, self.r, self.word = g, r, word
        self.n = 4*len(word)
        self.starts = np.repeat(np.deg2rad([s for _, _, s in windows(word)]), 2)
        a = radians(gaps(r)[0])
        b = np.array([0., a, 2*a])
        self.p = sqrt(r)*np.column_stack((np.cos(b), np.sin(b)))
        self.i, self.j = np.triu_indices(self.n, 1)
        self.bounds = [(lo, hi) for _ in range(self.n) for lo, hi in
                       ((-sqrt(r), sqrt(r)), (-sqrt(r), sqrt(r)),
                        (g+BUFFER, sqrt(r)), (BUFFER, SCALE*radians(WIDTH)-BUFFER))]

    def init(self, restart: int, rng: np.random.Generator) -> Array:
        uv = rng.normal(0., .20, (self.n, 2))
        if restart in (0, 2, 4):
            phi = rng.uniform(0., 2*np.pi)
            signs = np.tile([1., -1.], self.n//2)
            if restart != 0:
                signs *= np.repeat(rng.choice([-1., 1.], self.n//2), 2)
            uv = .55*uv + .24*signs[:, None]*np.array([cos(phi), sin(phi)])
        h = rng.uniform(max(self.g+.005, .32), .54, self.n)
        offsets = rng.uniform(0., 20., self.n//2)
        ends = rng.uniform(WIDTH-20., WIDTH, self.n//2)
        return np.column_stack((uv, h, SCALE*np.deg2rad(np.column_stack((offsets, ends)).ravel()))).ravel()

    def cart(self, z: Array) -> tuple[Array, Array]:
        q = z.reshape(-1, 4)
        angles = q[:, 3]/SCALE + self.starts
        dirs = np.column_stack((np.cos(angles), np.sin(angles)))
        return np.column_stack((q[:, :2], q[:, 2:3]*dirs)), dirs

    def upper(self, X: Array) -> tuple[Array, Array, Array, Array]:
        d = X[self.i]-X[self.j]
        norm = np.einsum("ij,ij->i", X, X)
        excess = np.einsum("ij,ij->i", d, d) - (1.-BUFFER)
        contact = norm[:, None] + self.r - 2*X[:, :2]@self.p.T - (1.-BUFFER)
        return d, excess, norm-(self.r-BUFFER), contact

    def loss(self, z: Array, target: float) -> tuple[float, Array]:
        X, dirs = self.cart(z)
        d, over, norm, contact = self.upper(X)
        over = np.maximum(0., over)
        norm = np.maximum(0., norm)
        contact = np.maximum(0., contact)
        delta = X[::2]-X[1::2]
        short = np.minimum(0., np.einsum("ij,ij->i", delta, delta)-target)
        grad = X*(norm+contact.sum(axis=1))[:, None]
        grad[:, :2] -= contact@self.p
        active = over > 0.
        i, j = self.i[active], self.j[active]
        action = over[active, None]*d[active]
        for c in range(4):
            grad[:, c] += (np.bincount(i, action[:, c], minlength=self.n)
                           - np.bincount(j, action[:, c], minlength=self.n))
        grad[::2] += short[:, None]*delta
        grad[1::2] -= short[:, None]*delta
        da = (grad[:, 3]*X[:, 2]-grad[:, 2]*X[:, 3])/SCALE
        dh = np.einsum("ij,ij->i", grad[:, 2:], dirs)
        val = (over@over + norm@norm + np.sum(contact**2) + short@short)/4
        return float(val), np.column_stack((grad[:, :2], dh, da)).ravel()

    def repair(self, z: Array) -> tuple[float, Array]:
        X, dirs = self.cart(z)
        q = z.reshape(-1, 4).copy()
        if max(float(v.max()) for v in self.upper(X)[1:]) > 0.:
            base = np.column_stack((np.zeros((self.n, 2)), (self.g+BUFFER)*dirs))
            move = X-base
            l, u = 0., 1.
            for _ in range(33):
                t = (l+u)/2
                if max(float(v.max()) for v in self.upper(base+t*move)[1:]) <= 0.:
                    l = t
                else:
                    u = t
            q[:, :2] *= l
            q[:, 2] = self.g+BUFFER + l*(q[:, 2]-(self.g+BUFFER))
            X, _ = self.cart(q.ravel())
        return float(np.linalg.norm(X[::2]-X[1::2], axis=1).min()), q.ravel()

    def solve(self, z: Array, limit: int) -> tuple[float, Array]:
        best = -1.
        saved = z
        ceiling = 1.
        for k in range(10):
            if k == 0:
                target = .99994
            elif k == 1 and best > .9999:
                target = min(.9999998, best+.00025)
            else:
                target = (best+ceiling)/2
            res = minimize(self.loss, z, args=(target**2,), jac=True,
                           method="L-BFGS-B", bounds=self.bounds,
                           options={"maxiter": limit, "maxcor": 15, "ftol": 1.e-19, "gtol": 2.e-11})
            actual, feasible = self.repair(res.x)
            if actual > best:
                best, saved = actual, feasible
            if actual < target-1.e-6:
                ceiling = target
            if ceiling-best < 1.e-7:
                break
            z = res.x if actual >= best-1.e-5 else saved
        return best, saved

    def record(self, z: Array, restart: int) -> Candidate:
        q = z.reshape(-1, 4).copy()
        q[:, 3] = np.rad2deg(q[:, 3]/SCALE+self.starts)
        return {"n": len(self.word), "r": self.r, "g": self.g, "omissions": self.word,
                "restart": restart, "sites": q.tolist()}


def omissions(n: int, restart: int, rng: np.random.Generator) -> Word:
    if restart < 2:
        return (2,)*n
    if restart == 2:
        return tuple(2 if j < n//2 else 1 for j in range(n))
    if restart == 3:
        return tuple(3*j//n for j in range(n))
    if restart == 4:
        return tuple(2-j%2 for j in range(n))
    if restart == 5:
        return tuple(j%3 for j in range(n))
    if restart == 6:
        return tuple(int(k) for k in rng.choice(3, size=n, p=(.1, .25, .65)))
    return tuple(int(k) for k in rng.integers(0, 3, n))


def verify(row: Candidate) -> dict[str, float]:
    """Scalar replay from saved angle lifts, with no search-object or loss use."""
    n, r, g = int(row["n"]), float(row["r"]), float(row["g"])
    word = tuple(row["omissions"])
    sites = row["sites"]
    assert n in NS and (r, g) in RG and len(word) == n and set(word) <= {0, 1, 2}
    assert len(sites) == 4*n
    a, b, c = gaps(r)
    contacts: list[Point] = [(sqrt(r)*cos(radians(t)), sqrt(r)*sin(radians(t)), 0., 0.)
                             for t in (0., a, a+b)]
    pts: list[Point] = []
    seam_slack = float("inf")
    for (_, _, start), pair in zip(windows(word), range(0, 4*n, 2), strict=True):
        for x, y, h, angle in sites[pair:pair+2]:
            seam_slack = min(seam_slack, angle-start, start+WIDTH-angle)
            pts.append((x, y, h*cos(radians(angle)), h*sin(radians(angle))))
    out = {
        "min_length": min(dist(pts[i], pts[i+1]) for i in range(0, 4*n, 2)),
        "gap0_deg": a, "gap1_deg": b, "gap2_deg": c,
        "max_site_norm2_minus_r": max(sum(x*x for x in p)-r for p in pts),
        "max_site_dist_minus_1": max(dist(p, q)-1 for p, q in combinations(pts, 2)),
        "max_site_contact_dist_minus_1": max(dist(p, q)-1 for p in pts for q in contacts),
        "max_contact_dist_minus_1": max(dist(p, q)-1 for p, q in combinations(contacts, 2)),
        "min_height_minus_g": min(hypot(p[2], p[3])-g for p in pts),
        "min_window_slack_deg": seam_slack,
    }
    assert max(out[k] for k in ("max_site_norm2_minus_r", "max_site_dist_minus_1",
                                "max_site_contact_dist_minus_1")) < 0.
    assert out["max_contact_dist_minus_1"] <= 1.e-14
    assert min(out[k] for k in ("min_height_minus_g", "min_window_slack_deg")) > 0.
    return out


def replay() -> None:
    data: list[Candidate] = json.loads((ROOT/"best.json").read_text())
    assert [(row["n"], row["r"], row["g"]) for row in data] == [(n, r, g) for n in NS for r, g in RG]
    with (ROOT/"cells.tsv").open() as f:
        summary = list(csv.DictReader(f, delimiter="\t"))
    assert len(summary) == len(data)
    for row, tsv in zip(data, summary, strict=True):
        assert (int(tsv["n"]), float(tsv["r"]), float(tsv["g"])) == (row["n"], row["r"], row["g"])
        assert tsv["omissions"] == "".join(map(str, row["omissions"]))
        assert int(tsv["restart"]) == row["restart"]
        assert all(abs(v-float(tsv[k])) <= 2.e-12 for k, v in verify(row).items())
    lengths = [verify(row)["min_length"] for row in data]
    print(f"Numerical replay: {len(lengths)} cells; range {min(lengths):.12f} to {max(lengths):.12f}; "
          f"{sum(x > T for x in lengths)} above {T}.")


def grid(limit: int) -> None:
    data: list[Candidate] = []
    for n in NS:
        for idx, (r, g) in enumerate(RG):
            candidates = []
            for restart in range(8):
                rng = np.random.default_rng(14000+1000*n+10*idx+restart)
                cell = Cell(r, g, omissions(n, restart, rng))
                predicted, q = cell.solve(cell.init(restart, rng), limit)
                row = cell.record(q, restart)
                actual = verify(row)["min_length"]
                assert abs(actual-predicted) < 1.e-12
                candidates.append((actual, row))
            won, row = max(candidates, key=lambda x: x[0])
            data.append(row)
            (ROOT/"best.json").write_text(json.dumps(data, indent=1)+"\n")
            rows = [{"n": q["n"], "r": q["r"], "g": q["g"], "restart": q["restart"],
                     "omissions": "".join(map(str, q["omissions"])), **verify(q)} for q in data]
            with (ROOT/"cells.tsv").open("w") as f:
                out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
                out.writeheader()
                out.writerows(rows)
            print(n, r, g, f"{won:.12f}", rows[-1]["omissions"], flush=True)
    replay()


def gradient_check() -> None:
    rng = np.random.default_rng(112)
    cell = Cell(.3277, .29, (2, 1, 0, 2))
    z = cell.init(1, rng)
    direction = rng.normal(size=z.shape)
    direction /= np.linalg.norm(direction)
    fd = (cell.loss(z+1.e-6*direction, .9998)[0] - cell.loss(z-1.e-6*direction, .9998)[0])/2.e-6
    exact = float(cell.loss(z, .9998)[1]@direction)
    assert abs(fd-exact) < 1.e-8, (fd, exact)
    print(f"Directional derivative difference: {abs(fd-exact):.2e}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--check-gradient", action="store_true")
    cli.add_argument("--maxiter", type=int, default=700)
    args = cli.parse_args()
    if args.verify:
        replay()
    elif args.check_gradient:
        gradient_check()
    else:
        grid(args.maxiter)
