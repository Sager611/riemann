"""Multistart fixed-owner search with explicit activation anchors."""
from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from itertools import product
from math import sqrt
from time import monotonic

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from replay import NS, RGS, ROOT, Row, certify, lower, starts

A = NDArray[np.float64]
I = NDArray[np.int64]
S = .45
B = 2.e-7
W = np.deg2rad(120.04)*S
TARGET = .999952


def contacts(r: float) -> A:
    c = 1-.5/r
    s = sqrt(1-c*c)
    return sqrt(r)*np.array([[1., 0.], [c, s], [2*c*c-1, 2*c*s]])


def polar(x: A) -> A:
    return np.column_stack((x[:, :2], np.hypot(x[:, 2], x[:, 3]),
                            S*np.arctan2(x[:, 3], x[:, 2])))


def from_lifts(x: A) -> A:
    q = x.copy()
    q[:, 3] *= np.pi/180*S
    return q


def cart(q: A, base: A | float = 0.) -> tuple[A, A]:
    th = (q[:, 3]+base)/S
    u = np.column_stack((np.cos(th), np.sin(th)))
    return np.column_stack((q[:, :2], q[:, 2:3]*u)), u


def norm2(x: A) -> A:
    return np.einsum("...i,...i->...", x, x)


class Cell:
    def __init__(self, rs: str, g: float, word: list[int], owners: I) -> None:
        self.rs, self.r, self.g, self.word, self.owners = rs, (float(rs) if "/" not in rs else 1/3), g, word, owners
        self.n = len(owners)
        self.used = sorted(map(int, np.unique(owners)))
        self.labels = np.r_[owners, np.repeat(self.used, 2)]
        anchors = self.n+2*np.arange(len(self.used))
        low = dict(zip(self.used, anchors, strict=True))
        self.low = np.asarray([low[k] for k in self.labels])
        self.ge, = np.nonzero(np.arange(len(self.labels)) != self.low)
        self.gl = self.low[self.ge]
        self.base = np.r_[np.repeat(np.deg2rad(np.array(starts(word), dtype=float))*S, 2),
                          np.zeros(2*len(self.used))]
        self.m = len(self.base)
        self.p = contacts(self.r)
        self.other = np.stack([np.flatnonzero(k != np.arange(3)) for k in self.labels])
        self.normal = self.p[self.other]-self.p[self.labels, None, :]
        self.i, self.j = np.triu_indices(self.m, 1)
        self.a = np.arange(0, self.m, 2)
        self.b = self.a+1
        R = sqrt(self.r)
        self.bounds = [item for k in range(self.m) for item in
                       ((-R, R), (-R, R), (g+B, R),
                        (B, W-B) if k < self.n else (-6., 6.))]

    def quantitative(self, z: A) -> tuple[A, A, A, A, A, A, A, A, A]:
        q = z.reshape(-1, 4)
        x, u = cart(q, self.base)
        nx = norm2(x)
        d = x[self.i]-x[self.j]
        ct = nx[:, None]+self.r-2*x[:, :2]@self.p.T
        own = np.einsum("imk,ik->im", self.normal, q[:, :2])
        gh = q[self.gl, 2]-q[self.ge, 2]
        long = x[self.a]-x[self.b]
        return x, u, nx, d, ct, own, gh, long, norm2(long)

    def loss(self, z: A, goal: float, ag: float, ww: float = 1.) -> tuple[float, A]:
        x, u, nx, d, ct, own, gh, long, ll = self.quantitative(z)
        over, nor, con, ow, gate = (np.maximum(v, 0.) for v in
            (norm2(d)-1+B, nx-self.r+B, ct-1+B, own+B, gh+B))
        goals = np.r_[np.full(self.n//2, goal**2), np.full(len(self.used), ag**2)]
        sh = np.minimum(ll-goals, 0.)
        weights = np.r_[np.full(self.n//2, ww), np.ones(len(self.used))]
        val = ((over@over+nor@nor+np.sum(con**2)+(weights*sh)@sh)/4
               + (np.sum(ow**2)+gate@gate)/2)
        gr = x*(nor+con.sum(axis=1))[:, None]
        gr[:, :2] += -con@self.p + np.einsum("im,imk->ik", ow, self.normal)
        mask = over > 0.
        i, j = self.i[mask], self.j[mask]
        move = over[mask, None]*d[mask]
        for c in range(4):
            gr[:, c] += (np.bincount(i, move[:, c], minlength=self.m)
                         - np.bincount(j, move[:, c], minlength=self.m))
        ll_gr = (weights*sh)[:, None]*long
        gr[self.a] += ll_gr
        gr[self.b] -= ll_gr
        dh = (np.einsum("ij,ij->i", gr[:, 2:], u)
              + np.bincount(self.gl, gate, minlength=self.m)
              - np.bincount(self.ge, gate, minlength=self.m))
        dt = (gr[:, 3]*x[:, 2]-gr[:, 2]*x[:, 3])/S
        return float(val), np.column_stack((gr[:, :2], dh, dt)).ravel()

    def record(self, z: A, restart: int) -> Row:
        x, _ = cart(z.reshape(-1, 4), self.base)
        return {"r": self.rs, "n": len(self.word), "omissions": self.word,
                "owners": self.owners.tolist(), "sites": np.round(x, 14).tolist(), "restart": restart}

    def metrics(self, z: A) -> tuple[float, float, float]:
        _, _, nx, d, ct, own, gh, _, ll = self.quantitative(z)
        bad = max(float(v.max()) for v in (nx-self.r, norm2(d)-1, ct-1, own, gh))
        return float(np.sqrt(ll[:self.n//2].min())), float(np.sqrt(ll[self.n//2:].min())), bad

    def init(self, q: A, rng: np.random.Generator, warm: A | None) -> A:
        # q already contains unwrapped, absolute window bearings.
        x, _ = cart(q)
        p0 = q.copy()
        p0[:, 3] -= self.base[:self.n]
        p0[:, 3] = np.clip(p0[:, 3], B, W-B)
        p0[:, 2] = np.maximum(p0[:, 2], self.g+B)
        ans = [p0]
        for k in self.used:
            if warm is not None and np.shape(warm) == (3, 2, 4) and np.isfinite(warm[k]).all():
                pair = warm[k].copy()
            else:
                h0 = float(np.clip(np.min(q[self.owners == k, 2])-.003, self.g+B, .49))
                c = np.arctan2(self.p[k, 1], self.p[k, 0])
                count = 384
                theta = rng.uniform(-np.pi, np.pi, count)
                sg = rng.choice([-1., 1.], count)
                h = np.column_stack((np.clip(h0+rng.uniform(-.022, .07, count), self.g+B, .52),
                                     rng.uniform(.465, .565, count)))
                h[:, 1] = np.maximum(h[:, 0]+.001, h[:, 1])
                th = np.column_stack((theta, theta+np.pi+rng.normal(0., .18, count)))
                phi = c+sg[:, None]*np.array([1., -1.])[None, :]*rng.uniform(.5, 1.05, (count, 2))
                radius = np.minimum(np.sqrt(np.maximum(self.r-h*h, .001)),
                                    rng.uniform(.025, .37, (count, 2)))*.98
                trial = np.stack((radius*np.cos(phi), radius*np.sin(phi), h, S*th), axis=2)
                xx, _ = cart(trial.reshape(-1, 4))
                xx = xx.reshape(-1, 2, 4)
                over = np.maximum(norm2(xx[:, :, None, :]-x[None, None, :, :])-1, 0.)
                ct = norm2(xx)[:, :, None]+self.r-2*xx[:, :, :2]@self.p.T
                own = xx[:, :, :2]@self.p.T - (xx[:, :, :2]@self.p[k])[:, :, None]
                ll = norm2(xx[:, 0]-xx[:, 1])
                score = (np.sum(over**2, axis=(1, 2))+
                         np.sum(np.maximum(ct-1, 0.)**2, axis=(1, 2))+
                         np.sum(np.maximum(own, 0.)**2, axis=(1, 2))+
                         4*np.maximum(TARGET**2-ll, 0.)**2+4*np.maximum(h[:, 0]-h0, 0.)**2)
                pair = trial[score.argmin()]
            pair[:, 2] = np.maximum(pair[:, 2], self.g+B)
            ans.append(pair)
            x = np.concatenate((x, cart(pair)[0]))
        return np.concatenate(ans).ravel()


def load(name: str) -> str:
    return (ROOT.parent/name).read_text()


def sources(rs: str) -> list[A]:
    r = .322 if rs == "0.322" else 1/3
    if r == .322:
        first = from_lifts(np.array(json.loads(load("arcunit/witness.json"))["sites"]))
        extra = [from_lifts(np.array(t["sites"])) for t in json.loads(load("arcrext/best.json"))
                 if t["r"] == r and t["n"] in (8, 12)]
        return [first]+extra+[from_lifts(np.array(json.loads(load("arcrcover/witness.json"))["sites"]))]
    first = polar(np.array(json.loads(load("arcunitend/witness.json"))["raw"], dtype=float))
    return [first]+[from_lifts(np.array(t["sites"])) for t in json.loads(load("arcrext/best.json"))
                    if t["r"] == r and t["n"] in (8, 12)]


def seed(source: A, n: int, restart: int, rng: np.random.Generator) -> tuple[list[int], A]:
    q = source.reshape(-1, 2, 4).copy()
    if restart >= 2:
        q[:, :, 3] += S*np.deg2rad(float(rng.choice([0, 120, 240])) + rng.uniform(-60/n, 60/n))
    s = np.deg2rad(120*np.arange(3*n).reshape(3, -1).T.ravel()/n)*S
    th = q[None, :, :, 3]
    lifted = s[:, None, None]+(th-s[:, None, None]+(2*np.pi*S-W)/2)%(2*np.pi*S)-(2*np.pi*S-W)/2
    outside = np.maximum(np.maximum(s[:, None, None]-lifted, lifted-s[:, None, None]-W), 0.)
    dist = np.sum(outside**2, axis=2)
    if restart >= 4:
        dist += rng.uniform(0., (.04 if restart == 4 else .012)**2, dist.shape)
    fit = dist.argmin(axis=1)
    if restart in (0, 1, 2, 3):
        word = [2]*n
    else:
        word = dist.min(axis=1).reshape(n, 3).argmax(axis=1).tolist()
        if restart == 7:
            word = [int(rng.integers(3)) if rng.random() < .35 else k for k in word]
    rows = np.array([3*j+k for j, omit in enumerate(word) for k in range(3) if k != omit])
    pts = q[fit[rows]].copy()
    pts[:, :, 3] = lifted[rows, fit[rows]]
    pts = pts.reshape(-1, 4)
    if restart in (2, 4, 6, 7):
        pts[:, :2] += rng.normal(0., .025 if restart < 6 else .07, pts[:, :2].shape)
        pts[:, 2] += rng.normal(0., .012 if restart < 6 else .03, pts.shape[0])
    return word, pts


class Budget(Exception):
    pass


def search(iters: int, seconds: float, restarts: int) -> None:
    end = monotonic()+seconds
    rng = np.random.default_rng(349912)
    source = {r: sources(r) for r, _ in RGS}
    best: dict[tuple[str, int], Row] = {}
    vals: dict[tuple[str, int], QPair] = {}
    raw_rows: list[dict[str, str | int | float]] = []
    carry: dict[tuple[str, int], tuple[Cell, A, float]] = {}

    def callback(_: A) -> None:
        if monotonic() >= end:
            raise Budget

    def save(name: str, data: list[Row] | list[dict[str, str | int | float]]) -> None:
        tmp = ROOT/(name+".new")
        tmp.write_text(json.dumps(data, separators=(",", ":"))+"\n")
        tmp.replace(ROOT/name)

    print("r\tn\trestart\twindow_fit\tanchor_fit", flush=True)
    for restart, (n, (rs, gs)) in product(range(restarts), product(NS, RGS)):
        if monotonic() >= end:
            break
        key = rs, n
        r = float(rs) if "/" not in rs else 1/3
        sets = source[rs]
        if restart in (1, 3, 5) and key in carry:
            c, zz, _ = carry[key]
            z = zz.copy()
            if restart != 1:
                z += rng.normal(0., .012 if restart == 3 else .026, z.shape)
        else:
            src = sets[0 if restart < 2 else restart % len(sets)]
            warm = None
            if restart in (2, 6):
                other = [k for k in best if k[0] == rs and k[1] != n]
                if other:
                    prev = best[min(other, key=lambda k: abs(k[1]-n))]
                    pp = polar(np.array(prev["sites"]))
                    warm = np.full((3, 2, 4), np.nan)
                    for j, k in enumerate(sorted(set(prev["owners"]))):
                        warm[k] = pp[4*prev["n"]+2*j:4*prev["n"]+2*j+2]
                    src = pp[:4*prev["n"]]
            word, pts = seed(src, n, restart, rng)
            owners = np.asarray((pts[:, :2]@contacts(r).T).argmax(axis=1), dtype=np.int64)
            c = Cell(rs, float(gs), word, owners)
            z = c.init(pts, rng, warm)
        v = rng.normal(size=z.shape)
        v /= np.linalg.norm(v)
        val, grad = c.loss(z, TARGET, TARGET)
        step = 1.e-6
        numeric = (c.loss(z+step*v, TARGET, TARGET)[0]-c.loss(z-step*v, TARGET, TARGET)[0])/(2*step)
        if abs(numeric-grad@v) > 2.e-7:
            raise RuntimeError(f"gradient mismatch {numeric} vs {grad@v} at {val}")
        pri: float | None = None
        fit = "-\t-"
        local_best = 0.
        tasks = [(TARGET, TARGET, 1., iters), (.999995, .999965, 1., iters//2),
                 (.995, TARGET, 1., iters//2), (.979, TARGET, .4, iters//3),
                 (.93, TARGET, .2, iters//3)]
        try:
            for j, (goal, ag, ww, lim) in enumerate(tasks):
                if j == 1 and local_best == 0.:
                    continue
                if j > 1 and local_best > .9999:
                    break
                if j >= 3 and local_best > goal:
                    continue
                res = minimize(c.loss, z, args=(goal, ag, ww), jac=True, method="L-BFGS-B",
                               bounds=c.bounds, callback=callback,
                               options={"maxiter": lim, "maxcor": 24, "ftol": 2.e-20, "gtol": 4.e-11})
                z = res.x
                wl, al, excess = c.metrics(z)
                if j == 0:
                    pri = float(res.fun)
                    raw_rows.append({"r": rs, "n": n, "restart": restart, "loss": pri,
                                     "window_raw": wl, "anchor_raw": al, "excess_raw": excess,
                                     "word": "".join(map(str, c.word))})
                    save("losses.json", raw_rows)
                    if key not in carry or pri < carry[key][2]:
                        carry[key] = c, z.copy(), pri
                if excess >= -1.e-11 or al <= .9999 or wl <= local_best:
                    continue
                row = c.record(z, restart)
                try:
                    win, anch = certify(row)
                except ValueError:
                    continue
                local_best = wl
                fit = f"{lower(win)}\t{lower(anch)}"
                if key not in vals or (win, anch) > vals[key]:
                    vals[key], best[key] = (win, anch), row
                    save("witnesses.json", list(best.values()))
        except Budget:
            break
        print(rs, n, restart, fit, sep="\t", flush=True)


QPair = tuple[Q, Q]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--iters", type=int, default=1900)
    cli.add_argument("--seconds", type=float, default=1600)
    cli.add_argument("--restarts", type=int, default=8)
    opt = cli.parse_args()
    search(opt.iters, opt.seconds, opt.restarts)
