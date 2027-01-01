"""Multistart active-gate search with one continuous chain of covered starts."""
from __future__ import annotations

import argparse
import json
from itertools import product
from math import sqrt
from time import monotonic

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from replay import G, ROOT, T, Row, certify, lower

A = NDArray[np.float64]
I = NDArray[np.int64]
S = .45
D = np.pi/180*S
W = 120.04*D
B = 2.e-7
TARGET = .999952


def nn(x: A) -> A:
    return np.einsum("...i,...i->...", x, x)


def contacts(r: float) -> A:
    c = 1-.5/r
    s = sqrt(1-c*c)
    return sqrt(r)*np.array([[1., 0.], [c, s], [2*c*c-1, 2*c*s]])


def polar(x: A) -> A:
    return np.column_stack((x[:, :2], np.hypot(x[:, 2], x[:, 3]),
                            S*np.arctan2(x[:, 3], x[:, 2])))


def cart(q: A) -> tuple[A, A]:
    th = q[:, 3]/S
    u = np.column_stack((np.cos(th), np.sin(th)))
    return np.column_stack((q[:, :2], q[:, 2:3]*u)), u


class Cell:
    def __init__(self, m: int, rs: str, owners: I) -> None:
        self.m, self.n, self.N, self.rs = m, 2*m, 2*m+6, rs
        self.r, self.g = float(1/3 if rs == "1/3" else rs), float(G[rs])
        self.owners = owners
        self.p = contacts(self.r)
        self.labels = np.r_[owners, [0, 0, 1, 1, 2, 2]]
        self.low = self.n+2*self.labels
        self.ge, = np.nonzero(np.arange(self.N) != self.low)
        self.gl = self.low[self.ge]
        self.other = np.stack([np.flatnonzero(k != np.arange(3)) for k in self.labels])
        self.normal = self.p[self.other]-self.p[self.labels, None, :]
        self.i, self.j = np.triu_indices(self.N, 1)
        self.a = np.arange(0, self.N, 2)
        self.b = self.a+1
        a, b = self.a[:m], self.b[:m]
        self.pos = np.r_[b[0], a[:-1], b[1:], a, b, self.N]
        self.neg = np.r_[self.N, a[1:], a[:-1], b, a, a[-1]]
        self.k = np.r_[W, np.zeros(m-1), np.full(m-1, W), np.zeros(m), np.full(m, W), -240*D]
        self.k -= 1.e-7
        r = sqrt(self.r)
        self.bounds = [entry for i in range(self.N) for entry in
                       ((-r, r), (-r, r), (self.g+B, r),
                        (-.3, 3.2) if i < self.n else (-6., 6.))]

    def angle(self, q: A) -> A:
        t = np.r_[q[:, 3], 0.]
        return t[self.pos]-t[self.neg]-self.k

    def upper(self, x: A) -> tuple[A, A, A, A, A]:
        nx = nn(x)
        dx = x[self.i]-x[self.j]
        ct = nx[:, None]+self.r-2*x[:, :2]@self.p.T
        ow = np.einsum("imk,ik->im", self.normal, x[:, :2])
        return dx, nn(dx)-1+B, nx-self.r+B, ct-1+B, ow+B

    def loss(self, z: A, dgoal: float, agoal: float, hw: float, dw: float) -> tuple[float, A]:
        q = z.reshape(-1, 4)
        x, u = cart(q)
        d, over, norm, ct, ow = self.upper(x)
        over, norm, ct, ow, ga, ang = (np.maximum(v, 0.) for v in
                                      (over, norm, ct, ow, q[self.gl, 2]-q[self.ge, 2]+B, self.angle(q)))
        long = x[self.a]-x[self.b]
        sh = np.minimum(nn(long)-np.r_[np.full(self.m, dgoal**2), np.full(3, agoal**2)], 0.)
        ws = np.r_[np.full(self.m, dw), np.ones(3)]
        val = ((hw*(over@over+norm@norm+np.sum(ct**2))+(ws*sh)@sh)/4
               + hw*(np.sum(ow**2)+ga@ga+ang@ang)/2)
        gr = hw*x*(norm+ct.sum(axis=1))[:, None]
        gr[:, :2] += hw*(-ct@self.p+np.einsum("im,imk->ik", ow, self.normal))
        mask = over > 0.
        i, j = self.i[mask], self.j[mask]
        move = hw*over[mask, None]*d[mask]
        for c in range(4):
            gr[:, c] += (np.bincount(i, move[:, c], minlength=self.N)
                         - np.bincount(j, move[:, c], minlength=self.N))
        mv = (ws*sh)[:, None]*long
        gr[self.a] += mv
        gr[self.b] -= mv
        dh = (np.einsum("ij,ij->i", gr[:, 2:], u) + hw*(
            np.bincount(self.gl, ga, minlength=self.N)-np.bincount(self.ge, ga, minlength=self.N)))
        da = (gr[:, 3]*x[:, 2]-gr[:, 2]*x[:, 3])/S + hw*(
            np.bincount(self.pos, ang, minlength=self.N+1)
            - np.bincount(self.neg, ang, minlength=self.N+1))[:self.N]
        return float(val), np.column_stack((gr[:, :2], dh, da)).ravel()

    def metrics(self, z: A) -> tuple[float, float, float, float]:
        q = z.reshape(-1, 4)
        x, _ = cart(q)
        ll = np.sqrt(nn(x[self.a]-x[self.b]))
        geom = max(float(v.max()) for v in self.upper(x)[1:])-B
        rest = max(float(self.angle(q).max())-1.e-7,
                   float((q[self.gl, 2]-q[self.ge, 2]).max()), self.g-float(q[:, 2].min()))
        return float(ll[:self.m].min()), float(ll[self.m:].min()), geom, rest

    def repair(self, z: A) -> A:
        q = z.reshape(-1, 4).copy()
        t = np.r_[q[:, 3], 0.]
        for _ in range(self.n+1):
            if np.max(t[self.pos]-t[self.neg]-self.k) < 1.e-12:
                break
            np.minimum.at(t, self.pos, t[self.neg]+self.k)
        q[:self.n, 3] = t[:self.n]-t[-1]
        q[:, 2] = np.maximum(q[:, 2], self.g+2*B)
        for k in range(3):
            members = self.ge[self.labels[self.ge] == k]
            low = self.n+2*k
            q[low, 2] = min(q[low, 2], float(q[members, 2].min())-B)
        x, u = cart(q)
        base = np.column_stack((.003*self.p[self.labels], (self.g+2*B)*u))
        base[self.ge, 2:] += 2*B*u[self.ge]
        delta = x-base
        lo, hi = 0., 1.
        if max(float(v.max()) for v in self.upper(x)[1:]) <= 0.:
            lo = 1.
        else:
            for _ in range(33):
                t0 = (lo+hi)/2
                if max(float(v.max()) for v in self.upper(base+t0*delta)[1:]) <= 0.:
                    lo = t0
                else:
                    hi = t0
        xx = base+lo*delta
        q[:, :2] = xx[:, :2]
        q[:, 2] = np.hypot(xx[:, 2], xx[:, 3])
        return q.ravel()

    def record(self, z: A, restart: int) -> Row:
        q = z.reshape(-1, 4)
        x, _ = cart(q)
        return {"r": self.rs, "m": self.m, "restart": restart, "owners": self.owners.tolist(),
                "sites": np.round(x, 15).tolist(), "lifts": np.floor(q[:self.n, 3]/(90*D)).astype(int).tolist()}


def load(name: str) -> str:
    return (ROOT.parent/name).read_text()


def sort(q: A) -> A:
    q = q.reshape(-1, 2, 4).copy()
    rev = q[:, 0, 3] > q[:, 1, 3]
    q[rev] = q[rev, ::-1]
    return q[np.argsort(q[:, 0, 3])]


def unwrap(q: A, mids: A) -> A:
    q = q.copy()
    q[:, 3] = mids+((q[:, 3]-mids+180*D)%(360*D))-180*D
    return q


def data(rs: str) -> tuple[list[A], A]:
    old = next(t for t in json.loads(load("arcactive/witnesses.json")) if t["r"] == rs and t["n"] == 12)
    p = polar(np.asarray(old["sites"], dtype=float))
    s = [120*j/12+120*k for j, omit in enumerate(old["omissions"])
         for k in range(3) if k != omit]
    active = sort(unwrap(p[:48], (np.repeat(s, 2)+60)*D))
    if rs == "0.322":
        ext = np.asarray(json.loads(load("arcunit/witness.json"))["sites"])
        cov = np.asarray(json.loads(load("arcrcover/witness.json"))["sites"])
        ext[:, 3] *= D
        cov[:, 3] *= D
        sets = [active, sort(ext), sort(cov)]
    else:
        ext = json.loads(load("arcunitend/witness.json"))
        xx = polar(np.asarray(ext["raw"], dtype=float))
        mid = np.asarray(ext["approx_bearings_deg"], dtype=float).ravel()*D
        sets = [active, sort(unwrap(xx, mid))]
    return sets, p[48:].reshape(3, 2, 4)


def initialize(m: int, sources: list[A], anchors: A, mode: int,
               rng: np.random.Generator) -> A:
    src = sources[[0, 1, 0, 2, 1, 0, 2, 1][mode] % len(sources)]
    gap = 240/m
    template = D*np.column_stack((gap*np.arange(1, m+1)+.01, 120.03+gap*np.arange(m)))
    if m == len(src) and mode in (0, 1, 4):
        q = src.copy()
    else:
        diff = (src[None, :, :, 3]-template[:, None, :])/D
        cost = np.sum(diff**2, axis=2)
        if mode >= 3:
            cost -= rng.uniform(0., 38., cost.shape)
        q = src[cost.argmin(axis=1)].copy()
        q[:, :, 3] = (q[:, :, 3]+2*template)/3 if mode in (0, 2) else template
    p = np.concatenate((q.reshape(-1, 4), anchors.reshape(-1, 4))).copy()
    if mode >= 3:
        p[:, :3] += rng.normal(0., .012 if mode != 6 else .026, p[:, :3].shape)
        p[2*m:, 3] += rng.normal(0., .05, 6)
    return p


class Budget(Exception):
    pass


class Found(Exception):
    pass


def save(name: str, data: list[Row] | list[dict[str, str | int | float]]) -> None:
    p = ROOT/name
    tmp = p.with_suffix(".new")
    tmp.write_text(json.dumps(data, separators=(",", ":"))+"\n")
    tmp.replace(p)


def search(seconds: float, iters: int, restarts: int) -> None:
    until = monotonic()+seconds
    rng = np.random.default_rng(591862)
    best: dict[tuple[str, int], Row] = {}
    feasible: dict[tuple[str, int], tuple[float, float]] = {}
    logs: list[dict[str, str | int | float]] = []
    carry: dict[int, tuple[float, Cell, A]] = {}
    for rs in G:
        sources, anchor = data(rs)
        completed = False
        carry.clear()
        for restart, m in product(range(restarts), (24, 32)):
            if monotonic() >= until:
                return
            z = initialize(m, sources, anchor, restart, rng)
            if restart in (2, 5, 7) and m in carry:
                _, _, zz = carry[m]
                oldq = zz.reshape(-1, 4)
                z = oldq.copy()
                if restart != 2:
                    z[:, :3] += rng.normal(0., .012 if restart == 5 else .026, z[:, :3].shape)
            own = np.asarray((z[:2*m, :2]@contacts(float(1/3 if rs == "1/3" else rs)).T)
                             .argmax(axis=1), dtype=np.int64)
            if restart in (4, 6, 7):
                dots = z[:2*m, :2]@contacts(float(1/3 if rs == "1/3" else rs)).T
                rank = dots.argsort(axis=1)
                mask = ((dots[np.arange(2*m), rank[:, 2]]-dots[np.arange(2*m), rank[:, 1]] < .05)
                        & (rng.random(2*m) < .35))
                own[mask] = rank[mask, 1]
            c = Cell(m, rs, own)
            z[:, 2] = np.maximum(z[:, 2], c.g+2*B)
            z = z.ravel()
            key = rs, m
            calls = 0

            def check(z0: A) -> None:
                d, a, geo, ang = c.metrics(z0)
                if d <= feasible.get(key, (0., 0.))[0] or a <= float(T) or max(geo, ang) > 2.e-12:
                    return
                rec = c.record(z0, restart)
                try:
                    dx, ax = certify(rec)
                except ValueError:
                    return
                feasible[key] = d, a
                best[key] = rec
                save("witnesses.json", list(best.values()))
                print(rs, m, restart, "CERTIFIED", lower(dx), lower(ax), flush=True)
                if dx > T*T:
                    raise Found

            def cb(z0: A) -> None:
                nonlocal calls
                if monotonic() >= until:
                    raise Budget
                calls += 1
                if calls % 40 == 0:
                    check(z0)

            v = rng.normal(size=z.shape)
            v /= np.linalg.norm(v)
            args = (TARGET, TARGET, 1., 1.)
            step = 1.e-6
            fd = (c.loss(z+step*v, *args)[0]-c.loss(z-step*v, *args)[0])/(2*step)
            err = abs(fd-c.loss(z, *args)[1]@v)
            if err > 2.e-7:
                raise RuntimeError(f"gradient: {err}")
            print(rs, m, restart, "START", c.metrics(z), flush=True)
            try:
                stages = ((TARGET, TARGET, 1., 1., iters), (TARGET, TARGET, 4., 1., iters),
                          (.999905, .99993, 2., 1., iters), (.997, TARGET, 3., 1., iters//2),
                          (.985, TARGET, 4., .8, iters//2), (.95, TARGET, 4., .5, iters//2),
                          (.8, TARGET, 4., .3, iters//3))
                for j, (dg, ag, hw, dw, limit) in enumerate(stages):
                    if j > 2 and feasible.get(key, (0., 0.))[0] >= dg:
                        break
                    res = minimize(c.loss, z, args=(dg, ag, hw, dw), jac=True, method="L-BFGS-B",
                                   bounds=c.bounds, callback=cb,
                                   options={"maxiter": limit, "maxcor": 28, "ftol": 2.e-21, "gtol": 8.e-12})
                    z = res.x
                    d, a, g, t = c.metrics(z)
                    fixed = c.repair(z)
                    d2, a2, g2, t2 = c.metrics(fixed)
                    print(rs, m, restart, j, f"{d:.10f} {a:.10f} {g:.2g} {t:.2g} "
                          f"{res.fun:.3g} | repair {d2:.10f} {a2:.10f}", flush=True)
                    logs.append({"r": rs, "m": m, "restart": restart, "stage": j, "raw_window": d,
                                 "raw_anchor": a, "geom_excess": g, "gate_angle_excess": t,
                                 "loss": float(res.fun), "repair_window": d2, "repair_anchor": a2,
                                 "repair_excess": max(g2, t2)})
                    save("losses.json", logs)
                    if j <= 2:
                        val = c.loss(z, TARGET, TARGET, 1., 1.)[0]
                        if val < carry.get(m, (float("inf"), c, z))[0]:
                            carry[m] = val, c, z.copy()
                    check(z)
                    check(fixed)
            except Budget:
                return
            except Found:
                completed = True
                break
        if not completed:
            break


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seconds", type=float, default=1700.)
    cli.add_argument("--iters", type=int, default=2400)
    cli.add_argument("--restarts", type=int, default=8)
    opt = cli.parse_args()
    search(opt.seconds, opt.iters, opt.restarts)
