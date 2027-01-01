"""Pinned fixed-phase chain pilot; NumPy + SciPy. Replay: pilot.py --check."""
from dataclasses import dataclass
from itertools import combinations
from math import acos, cos, dist, pi, sin, sqrt
from pathlib import Path
from typing import TypedDict
import argparse
import json

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
I = NDArray[np.int64]
T = .9999
TAU = 2*pi
CASES = ((.322, .300), (.3277, .300), (1/3, .285))
COUNTS = (1, 2, 3, 4, 6, 8)
EPS = 1e-6
HERE = Path(__file__).parent
DATA = HERE / "witnesses.json"


def contacts(r: float) -> A:
    a = acos(1 - 1/(2*r))
    return sqrt(r)*np.array([[1., 0.], [cos(a), sin(a)], [cos(a), -sin(a)]])


class Measure(TypedDict):
    g: float
    hmin: float
    hgap: float
    anchor: float
    chain: float
    diameter_sites: float
    diameter_contacts: float
    ball: float
    owner: float
    phase: float
    order: float
    v: float


class PointSet(TypedDict):
    marks: list[int]
    sites: list[list[float]]  # planar x,y, height, lifted angle in radians


class Cell(TypedDict):
    r: float
    floor: float
    m: int
    seed: int
    loss: float
    best: PointSet
    strict: PointSet | None


def measure(r: float, m: int, w: PointSet) -> Measure:
    sites, marks = w["sites"], w["marks"]
    p = [(float(x), float(y), 0., 0.) for x, y in contacts(r)]
    x = [(a, b, h*cos(t), h*sin(t)) for a, b, h, t in sites]
    chain = min(dist(x[i], x[i+1]) for i in range(2, len(x), 2))
    tags = [0, *(6*j+6 for j in range(m))]
    owner = min(
        sum(x[i][d]*(p[k][d]-p[l][d]) for d in (0, 1))
        for t, k in zip(tags, marks, strict=True) for i in (t, t+1)
        for l in range(3) if l != k
    )
    phase = order = TAU
    for j in range(m):
        start = TAU*(j/m + 1/24)
        angles = [s[3] for s in sites[2+6*j:8+6*j]]
        phase = min(phase, angles[0]-start, start+TAU-angles[-1])
        order = min(order, *(b-a for a, b in zip(angles, angles[1:])))
    g = sites[0][2]
    hmin = min(s[2] for s in sites[1:])
    assert sites[0][3] == 0.
    return dict(g=g, hmin=hmin, hgap=hmin-g, anchor=dist(x[0], x[1]), chain=chain,
                diameter_sites=max([dist(a, b) for a, b in combinations(x, 2)] +
                                   [dist(a, b) for a in x for b in p]),
                diameter_contacts=max(dist(a, b) for a, b in combinations(p, 2)),
                ball=max(sum(v*v for v in a) for a in x), owner=owner, phase=phase,
                order=order, v=sites[1][3])


def bottleneck(q: Measure) -> float:
    return min(q["anchor"], q["chain"])


def strict(r: float, floor: float, q: Measure) -> bool:
    return (q["g"] >= floor and q["hgap"] >= 0 and 0 <= q["v"] <= pi
            and bottleneck(q) > T+1e-8
            and q["diameter_sites"] < 1-1e-8 and q["diameter_contacts"] <= 1+1e-14
            and q["ball"] < r-1e-9 and q["owner"] > 1e-9
            and min(q["phase"], q["order"]) > 1e-8)


@dataclass
class Profile:
    target: float = T
    cap: float = 1.
    pad: float = 0.


class Mesh:
    def __init__(self, r: float, floor: float, m: int):
        self.r, self.floor, self.m = r, floor, m
        self.n = 6*m+2
        self.p = contacts(r)
        self.starts = TAU*(np.arange(m)/m+1/24)
        self.offset = np.r_[0., 0., np.repeat(self.starts, 6)]
        self.tags = np.r_[0, 6+6*np.arange(m)]
        self.tag_sites = (self.tags[:, None]+np.arange(2)).ravel()
        self.rows = np.arange(2*(m+1))

    def initial(self, seed: int, k: int, prior: list[Cell]) -> tuple[A, I]:
        rng = np.random.default_rng(seed)
        z = rng.uniform(-.29, .29, (self.n, 4))
        h = rng.uniform(.32, .53, self.n)
        g = self.floor + .003
        z[2:, 3] = np.tile(np.deg2rad([4, 99, 107, 199, 205, 354]), self.m)
        z[2:, 3] += rng.normal(0, .065, self.n-2)
        h[0], h[1] = g, .52
        z[0, 3], z[1, 3] = 0., rng.uniform(2.64, pi)
        own = ((z[self.tags, :2]+z[self.tags+1, :2])@self.p.T).argmax(axis=1)
        own[0] = k % 2   # apex and one base
        for i, t in enumerate(self.tags):
            d = self.p[own[i]]/sqrt(self.r)
            normal = np.array([-d[1], d[0]])
            z[t, :2] = rng.uniform(.23, .42)*d+rng.uniform(-.075, .075)*normal
            z[t+1, :2] = rng.uniform(.01, .125)*d+rng.uniform(-.03, .03)*normal
            if i:
                h[t], h[t+1] = rng.uniform(g, g+.10), rng.uniform(.47, .55)
                if (k+i) % 2:
                    z[[t, t+1], :2] = z[[t+1, t], :2]
                    h[[t, t+1]] = h[[t+1, t]]
        z[:, 2] = h
        smaller = [c for c in prior if c["r"] == self.r and c["m"] < self.m]
        if smaller and k >= 4:
            c = smaller[-1] if k < 6 else min(smaller, key=lambda a: a["loss"])
            prev = c["strict"] or c["best"]
            w = np.asarray(prev["sites"])
            if prev["marks"][0] == own[0]:
                z[:2] = w[:2]
            for i, s in enumerate(self.starts):
                starts = TAU*(np.arange(c["m"])/c["m"]+1/24)
                delta = (starts-s+pi) % TAU-pi
                j = int(np.argmin(np.abs(delta)))
                p = w[2+6*j:8+6*j].copy()
                p[:, 3] -= starts[j]
                p[:, 3] += delta[j]*(.9 if k < 6 else .45)
                p[:, 3] = np.clip(p[:, 3], 0, TAU)
                own[i+1] = prev["marks"][j+1]
                z[2+6*i:8+6*i] = p
            z[2:, :2] += rng.normal(0, .012, (self.n-2, 2))
        z[1:, 2] -= z[0, 2]
        return z.ravel(), own

    def bounds(self, t: Profile) -> list[tuple[float, float]]:
        b = [(-.59, .59), (-.59, .59), (self.floor, sqrt(self.r)), (0., 0.),
             (-.59, .59), (-.59, .59), (0., .3), (0., pi)]
        return b+[(-.59, .59), (-.59, .59), (0., .3), (t.pad, TAU-t.pad)]*(self.n-2)

    def loss(self, z: A, own: I, t: Profile) -> tuple[float, A]:
        a = z.reshape(self.n, 4)
        angles = a[:, 3]+self.offset
        dirs = np.column_stack((np.cos(angles), np.sin(angles)))
        h = a[:, 2].copy()
        h[1:] += h[0]
        x = np.column_stack((a[:, :2], h[:, None]*dirs))
        norm = (x*x).sum(axis=1)
        d2 = norm[:, None]+norm[None, :]-2*(x@x.T)
        over = np.maximum(0., d2-t.cap**2)
        delta = x[::2]-x[1::2]
        under = np.minimum(0., (delta*delta).sum(axis=1)-t.target**2)
        ball = np.maximum(0., norm-self.r+t.pad)
        contact = np.maximum(0., norm[:, None]+self.r-2*(x[:, :2]@self.p.T)-t.cap**2)
        plan = x[self.tag_sites, :2]
        ref = self.p[np.repeat(own, 2)]
        owner = np.maximum(0., plan@self.p.T-(plan*ref).sum(axis=1)[:, None]+t.pad)
        owner[self.rows, np.repeat(own, 2)] = 0.
        angles6 = a[2:, 3].reshape(-1, 6)
        order = np.maximum(0., angles6[:, :-1]-angles6[:, 1:]+t.pad)
        value = .5*float((over*over).sum()) + sum(float((q*q).sum()) for q in
                                                  (under, ball, contact, owner, order))
        grad = x*(over.sum(axis=1)+ball+contact.sum(axis=1))[:, None]-over@x
        grad[:, :2] -= contact@self.p
        grad[self.tag_sites, :2] += .5*(owner@self.p-owner.sum(axis=1)[:, None]*ref)
        grad[::2] += under[:, None]*delta
        grad[1::2] -= under[:, None]*delta
        angle = grad[:, 3]*x[:, 2]-grad[:, 2]*x[:, 3]
        a6 = angle[2:].reshape(-1, 6)
        a6[:, :-1] += .5*order
        a6[:, 1:] -= .5*order
        dh = (grad[:, 2:]*dirs).sum(axis=1)
        dh[0] = dh.sum()
        return .25*value, np.column_stack((grad[:, :2], dh, angle)).ravel()

    def solve(self, z: A, own: I, t: Profile, it: int) -> tuple[float, A]:
        res = minimize(self.loss, z, args=(own, t), jac=True, method="L-BFGS-B",
                       bounds=self.bounds(t), options=dict(maxiter=it, maxcor=25,
                                                          ftol=1e-20, gtol=1e-11))
        return float(res.fun), res.x

    def points(self, z: A, own: I) -> PointSet:
        a = z.reshape(self.n, 4).copy()
        a[1:, 2] += a[0, 2]
        a[:, 3] += self.offset
        return dict(marks=own.tolist(), sites=a.tolist())


def gradient_check() -> None:
    obj = Mesh(*CASES[0], 4)
    z, own = obj.initial(32, 0, [])
    rng = np.random.default_rng(625)
    d = rng.normal(size=len(z))
    t = Profile(T+.00006, 1-2e-6, EPS)
    _, grad = obj.loss(z, own, t)
    a, _ = obj.loss(z+1e-6*d, own, t)
    b, _ = obj.loss(z-1e-6*d, own, t)
    if abs((a-b)/2e-6-float(grad@d)) > 1e-7:
        raise ValueError("mixed-loss gradient check failed")


def pilot() -> None:
    gradient_check()
    cells: list[Cell] = []
    for r, floor in CASES:
        for m in COUNTS:
            obj = Mesh(r, floor, m)
            best: Cell | None = None
            witness: PointSet | None = None
            for k in range(8):
                seed = 1200+100*m+k
                a, own = obj.initial(seed, k, cells)
                val, z = obj.solve(a, own, Profile(), 1350)
                if best is None or val < best["loss"]:
                    best = dict(r=r, floor=floor, m=m, seed=seed, loss=val,
                                best=obj.points(z, own), strict=None)
                if val < 2e-9:
                    for target in (T+.00007, T+.000025, T+.000004):
                        if witness and bottleneck(measure(r, m, witness)) >= target-1e-7:
                            break
                        _, zz = obj.solve(z, own, Profile(target, 1-2e-6, EPS), 1000)
                        w = obj.points(zz, own)
                        q = measure(r, m, w)
                        if strict(r, floor, q):
                            if witness is None or bottleneck(q) > bottleneck(measure(r, m, witness)):
                                witness = w
                            break
                print(f"{r:.7f} {m} {seed} {val:.6e} strict={witness is not None}", flush=True)
            assert best is not None
            best["strict"] = witness
            cells.append(best)
            DATA.write_text("["+",\n".join(json.dumps(c, separators=(",", ":")) for c in cells)+"]\n")


def report(check_only: bool) -> None:
    cells: list[Cell] = json.loads(DATA.read_text())
    lines = [
        "# Numerical fixed-phase pilot",
        "",
        "Loss = ¼ sum of squared positive violations in the weak model at T=.9999 (squared distance/ball, score, or radians).",
        "Rows give the least loss over 8 restarts. All other columns use the strict witness if one passed replay, otherwise the least-loss iterate (**not necessarily feasible**).",
        "dmax excludes contact–contact pairs, whose maximum is 1 by construction. Owner and angle columns are minimum slacks; angles in radians.",
        "",
        "| r | g floor | m | least loss | loss seed | strict | g=hu | min other h | uv | min chain edge | dmax | max norm² | owner | phase | order |",
        "|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    n = 0
    for c in cells:
        r, m, floor = c["r"], c["m"], c["floor"]
        obj = Mesh(r, floor, m)
        z = np.asarray(c["best"]["sites"])
        z[1:, 2] -= z[0, 2]
        z[:, 3] -= obj.offset
        val, _ = obj.loss(z.ravel(), np.asarray(c["best"]["marks"]), Profile())
        if abs(val-c["loss"]) > 1e-13:
            raise ValueError(f"mixed loss did not replay: {r} {m}")
        shown = c["strict"] or c["best"]
        q = measure(r, m, shown)
        if c["strict"] is not None:
            if not strict(r, floor, q):
                raise ValueError(f"strict witness did not replay: {r} {m}")
            n += 1
        row = (q["g"], q["hmin"], q["anchor"], q["chain"], q["diameter_sites"],
               q["ball"], q["owner"], q["phase"], q["order"])
        lines.append(f"| {r:.7f} | {floor:.3f} | {m} | {c['loss']:.5e} | {c['seed']} | "
                     + ("yes" if c["strict"] else "no") + " | "
                     + " | ".join(f"{v:.10g}" for v in row) + " |")
    if len(cells) != len(CASES)*len(COUNTS):
        raise ValueError(f"incomplete table ({len(cells)} cells)")
    t = "\n".join(lines)+"\n"
    if check_only:
        if (HERE / "TABLE.md").read_text() != t:
            raise ValueError("table does not match replay")
    else:
        (HERE / "TABLE.md").write_text(t)
    print(f"Replayed {n} strict numerical witnesses and {len(cells)-n} local shortfalls.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.check:
        pilot()
    report(args.check)
