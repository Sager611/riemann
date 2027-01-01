"""Fixed omission chain search. Angles in output are lifts in degrees."""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from math import cos, dist, radians, sin, sqrt
from pathlib import Path
from time import monotonic
from typing import TypedDict

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
SCALE = .45 * np.pi / 180
CELLS = ((.322, .300), (1/3, .285))
MS = (12, 16, 24, 32)


class Row(TypedDict):
    r: float
    g: float
    width: float
    sites: list[list[float]]
    restart: int
    mode: str


class Seed(TypedDict):
    r: float
    omissions: list[int]
    sites: list[list[float]]


def contacts(r: float) -> A:
    c = 1 - .5/r
    s = sqrt(1-c*c)
    return sqrt(r)*np.array([[1., 0.], [c, s], [2*c*c-1, 2*c*s]])


def replay(row: Row) -> dict[str, float]:
    w, r, g, sites = row["width"], row["r"], row["g"], row["sites"]
    xyz = [(x, y, h*cos(radians(t)), h*sin(radians(t))) for x, y, h, t in sites]
    p = [(float(x), float(y), 0., 0.) for x, y in contacts(r)]
    a, b = [v[3] for v in sites[::2]], [v[3] for v in sites[1::2]]
    return {
        "min_length": min(dist(x, y) for x, y in zip(xyz[::2], xyz[1::2], strict=True)),
        "max_site_pair": max(dist(x, y) for x, y in combinations(xyz, 2)),
        "max_site_contact": max(dist(x, y) for x in xyz for y in p),
        "max_norm2": max(sum(z*z for z in v) for v in xyz),
        "min_height": min(v[2] for v in sites),
        "first_slack": w-b[0], "last_slack": a[-1]-240.,
        "join_slack": min(w+x-y for x, y in zip(a[:-1], b[1:], strict=True)),
        "min_a_increase": min(y-x for x, y in zip(a[:-1], a[1:], strict=True)),
        "min_span": min(y-x for x, y in zip(a, b, strict=True)),
        "max_span": max(y-x for x, y in zip(a, b, strict=True)),
    }


def meets(row: Row, strict: bool) -> bool:
    v = replay(row)
    cap, target, n, h, seam = (.99999, .99992, 1.e-6, 1.e-5, .00001) if strict else (1., .9999, 0., 0., 0.)
    return (v["min_length"] > target and max(v["max_site_pair"], v["max_site_contact"]) < cap
            and v["max_norm2"] < row["r"]-n and v["min_height"] > row["g"]+h
            and min(v["first_slack"], v["last_slack"], v["join_slack"],
                    v["min_a_increase"], v["min_span"], row["width"]-v["max_span"]) > seam)


class Cell:
    def __init__(self, m: int, r: float, g: float, strict: bool) -> None:
        self.m, self.n, self.r, self.g = m, 2*m, r, g
        self.mode = "buffered" if strict else "narrow"
        self.w = 120.04 if strict else 120.039
        self.cap = (.9999898 if strict else .99999998)**2
        self.norm = r - (1.05e-6 if strict else 2.e-8)
        self.h = g + (1.05e-5 if strict else 2.e-8)
        self.buf = (.0001 if strict else .000001)*SCALE
        self.goal = .9999202 if strict else .99990002
        self.p = contacts(r)
        self.i, self.j = np.triu_indices(self.n, 1)
        self.bounds = [t for _ in range(self.n) for t in
                       ((-sqrt(r), sqrt(r)), (-sqrt(r), sqrt(r)),
                        (self.h, sqrt(r)), (-.1, 3.13))]
        self.o = np.arange(0, self.n, 2)
        self.e = self.o + 1
        self.pos = np.r_[self.e[0], self.o[:-1], self.e[1:], self.o, self.e, self.o[-1]]
        self.neg = np.r_[self.n, self.o[1:], self.o[:-1], self.e, self.o, self.n]
        self.sign = np.ones(4*m)
        self.sign[-1] = -1.
        self.k = np.r_[self.w, np.zeros(m-1), np.full(m-1, self.w), np.zeros(m), np.full(m, self.w), -240.]*SCALE
        step = 240./m
        self.template = SCALE*np.column_stack((step*np.arange(1, m+1)+.004,
                                                self.w+step*np.arange(m)-.004)).ravel()

    def angles(self, t: A) -> A:
        tt = np.r_[t, 0.]
        return self.sign*(tt[self.pos]-tt[self.neg])-self.k+self.buf

    def init(self, source: A, rng: np.random.Generator, restart: int, carry: A | None) -> A:
        if carry is not None and restart in (1, 3, 5, 7):
            q = carry.reshape(-1, 4).copy()
            if restart != 1:
                q[:, :2] += rng.normal(0., .013 if restart == 3 else .05, (self.n, 2))
                q[:, 2] += rng.normal(0., .012, self.n)
                q[:, 3] += SCALE*rng.normal(0., .8, self.n)
            return q.ravel()
        t = self.template / SCALE
        if restart in (4, 6):
            t = t + rng.normal(0., 2., self.n)
        a, b = t[::2], t[1::2]
        weights = (source[:, 0, 3]-a[:, None])**2 + (source[:, 1, 3]-b[:, None])**2
        if restart in (2, 6):
            weights -= rng.uniform(0., 55., weights.shape)
        q = source[weights.argmin(axis=1)].reshape(-1, 4).copy()
        if restart == 4:
            q[:, :2] += rng.normal(0., .1, (self.n, 2))
        if restart == 6:
            q[:, :2] = .66*q[:, :2]+rng.normal(0., .095, (self.n, 2))
            q[:, 2] += rng.normal(0., .035, self.n)
        q[:, 3] = t*SCALE
        q[:, 2] = np.maximum(q[:, 2], self.h)
        return q.ravel()

    def cart(self, q: A) -> tuple[A, A]:
        angle = q[:, 3]/(.45)
        u = np.column_stack((np.cos(angle), np.sin(angle)))
        return np.column_stack((q[:, :2], q[:, 2:3]*u)), u

    def upper(self, x: A) -> tuple[A, A, A, A]:
        d = x[self.i]-x[self.j]
        norm = np.einsum("ij,ij->i", x, x)
        return (d, np.einsum("ij,ij->i", d, d)-self.cap, norm-self.norm,
                norm[:, None]+self.r-2*x[:, :2]@self.p.T-self.cap)

    def loss(self, z: A, goal: float, aw: float) -> tuple[float, A]:
        q = z.reshape(-1, 4)
        x, u = self.cart(q)
        d, over, norm, ct = self.upper(x)
        over, norm, ct = (np.maximum(v, 0.) for v in (over, norm, ct))
        long = x[::2]-x[1::2]
        short = np.minimum(np.einsum("ij,ij->i", long, long)-goal**2, 0.)
        ang = np.maximum(self.angles(q[:, 3]), 0.)
        val = (over@over + norm@norm + np.sum(ct**2) + short@short)/4 + .5*aw*(ang@ang)
        gr = x*(norm+ct.sum(axis=1))[:, None]
        gr[:, :2] -= ct@self.p
        select = over > 0.
        i, j = self.i[select], self.j[select]
        move = over[select, None]*d[select]
        for c in range(4):
            gr[:, c] += (np.bincount(i, move[:, c], minlength=self.n)
                         - np.bincount(j, move[:, c], minlength=self.n))
        gr[::2] += short[:, None]*long
        gr[1::2] -= short[:, None]*long
        da = (gr[:, 3]*x[:, 2]-gr[:, 2]*x[:, 3])/.45
        v = aw*ang*self.sign
        da += (np.bincount(self.pos, v, minlength=self.n+1)
               - np.bincount(self.neg, v, minlength=self.n+1))[:self.n]
        return float(val), np.column_stack((gr[:, :2], np.einsum("ij,ij->i", gr[:, 2:], u), da)).ravel()

    def repair(self, z: A) -> A:
        q = z.reshape(-1, 4).copy()
        q[:, 2] = np.maximum(self.h, q[:, 2])
        t = self.angles(q[:, 3])
        active = t > 0.
        if np.any(active):
            base = self.angles(self.template)[active]
            l = np.min(-base/(t[active]-base))
            q[:, 3] = self.template+l*(1.-1.e-8)*(q[:, 3]-self.template)
        x, u = self.cart(q)
        if max(float(v.max()) for v in self.upper(x)[1:]) > 0.:
            base = np.column_stack((np.zeros((self.n, 2)), self.h*u))
            move = x-base
            l, hi = 0., 1.
            for _ in range(33):
                t = (l+hi)/2
                if max(float(v.max()) for v in self.upper(base+t*move)[1:]) <= 0.:
                    l = t
                else:
                    hi = t
            q[:, :2] *= l
            q[:, 2] = self.h+l*(q[:, 2]-self.h)
        return q.ravel()

    def record(self, z: A, restart: int) -> Row:
        q = z.reshape(-1, 4).copy()
        q[:, 3] /= SCALE
        return {"r": self.r, "g": self.g, "width": self.w, "sites": q.tolist(),
                "restart": restart, "mode": self.mode}


class Found(Exception):
    def __init__(self, row: Row) -> None:
        self.row = row


def write_json(name: str, data: Row | list[Row]) -> None:
    path = ROOT/name
    spill = path.with_suffix(".new")
    spill.write_text(json.dumps(data, indent=1)+"\n")
    spill.replace(path)


def search(seconds: float, iters: int, narrow: bool) -> None:
    start = monotonic()
    old: list[Seed] = json.loads(
        (ROOT.parent/"arcrext"/"best.json").read_text())
    source = {r: np.concatenate([np.asarray(row["sites"], dtype=float).reshape(-1, 2, 4)
                                  for row in old if row["r"] == r and set(row["omissions"]) == {2}])
              for r, _ in CELLS}
    rng = np.random.default_rng(140409)
    done: list[Row] = []
    failed: dict[tuple[int, float], A] = {}
    for strict in ((True, False) if not narrow else (False,)):
        for restart in range(8):
            for m in MS:
                for r, g in CELLS:
                    if monotonic()-start >= seconds:
                        return
                    key = (m, r)
                    cell = Cell(m, r, g, strict)
                    seeds = source[r]
                    if narrow:
                        prev = ROOT/"buffered.json"
                        if prev.exists():
                            seeds = np.concatenate((seeds, *(np.asarray(q["sites"]).reshape(-1, 2, 4)
                                                      for q in json.loads(prev.read_text()) if q["r"] == r)))
                    z = cell.init(seeds, rng, restart, failed.get(key))
                    vals: list[tuple[float, float, A, Row]] = []
                    best = 1.
                    calls = 0

                    def callback(zz: A) -> None:
                        nonlocal best, calls
                        calls += 1
                        if calls % 25:
                            return
                        lv = cell.loss(zz, cell.goal, 1.)[0]
                        if lv < min(best, 2.e-13):
                            best = lv
                            row = cell.record(zz, restart)
                            if meets(row, strict):
                                raise Found(row)

                    d = rng.normal(size=z.shape)
                    d /= np.linalg.norm(d)
                    err = abs((cell.loss(z+1.e-6*d, cell.goal, 1.)[0]-
                               cell.loss(z-1.e-6*d, cell.goal, 1.)[0])/2.e-6 -
                              cell.loss(z, cell.goal, 1.)[1]@d)
                    assert err < 2.e-7, err
                    try:
                        for aw, limit in ((1., iters), (4., iters//2)):
                            res = minimize(cell.loss, z, args=(cell.goal, aw), jac=True,
                                           method="L-BFGS-B", bounds=cell.bounds, callback=callback,
                                           options={"maxiter": limit, "maxcor": 25, "ftol": 1.e-21, "gtol": 8.e-12})
                            z = res.x
                            row = cell.record(z, restart)
                            if meets(row, strict):
                                raise Found(row)
                            repair = cell.record(cell.repair(z), restart)
                            score = replay(repair)["min_length"]
                            vals.append((score, float(res.fun), z, repair))
                            if meets(repair, strict):
                                raise Found(repair)
                    except Found as found:
                        write_json("witness.json", found.row)
                        print(cell.mode, m, r, restart, "FIT", replay(found.row), flush=True)
                        return
                    score, loss, z, repair = max(vals, key=lambda val: val[0])
                    failed[key] = z
                    done.append(repair)
                    write_json(cell.mode+".json", [x for x in done if x["mode"] == cell.mode])
                    print(cell.mode, m, r, restart, f"{score:.10f} {loss:.3e}", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seconds", type=float, default=900.)
    cli.add_argument("--iters", type=int, default=1800)
    cli.add_argument("--narrow", action="store_true")
    cli.add_argument("--replay", type=Path)
    opt = cli.parse_args()
    if opt.replay:
        row = json.loads(opt.replay.read_text())
        print(replay(row))
        assert meets(row, row["mode"] == "buffered")
    else:
        search(opt.seconds, opt.iters, opt.narrow)
