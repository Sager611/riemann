"""Numerical pilot: chained triples, q-1 positive turns. No universal claims."""
import argparse
import csv
import json
from math import acos, cos, pi, sin, sqrt
from pathlib import Path
from time import monotonic

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
I = NDArray[np.int64]
TAU, G, T, EPS = 2*pi, .27, .9999, 2e-10
RADII = (.322, .3277, .331, 1/3)
HERE = Path(__file__).resolve().parent


class Cycle:
    def __init__(self, q: int, r: float, shape: str, owner: I) -> None:
        self.q, self.r, self.shape, self.owner = q, r, shape, owner
        self.n, self.total = 6*q, TAU*(q-1)
        self.phase = np.repeat(np.arange(q)*(self.total/q), 6)
        self.template = np.tile(np.array([.02, .10, .12, .20, .22, .30])*TAU, q)
        a = TAU/3 if shape == "eq" else acos(1-1/(2*r))
        self.p = sqrt(r)*np.array([[1., 0.], [cos(a), sin(a)], [cos(a), -sin(a)]])
        self.i, self.j = np.triu_indices(self.n, 1)
        self.tags = np.repeat(6*np.arange(q)+4, 2) + np.tile([0, 1], q)
        self.owners = np.repeat(owner, 2)
        self.v = self.p[self.owners]

    def init(self, seed: int) -> A:
        rng = np.random.default_rng(seed)
        z = rng.uniform(-.26, .26, (self.n, 4))
        z[self.tags, :2] += .2*self.v
        z[:, 2] = rng.uniform(.36, .55, self.n)
        z[:, 3] = self.template + rng.normal(0., .045, self.n)
        return z

    def points(self, z: A) -> tuple[A, A]:
        angle = self.phase + z[:, 3]
        dirs = np.column_stack((np.cos(angle), np.sin(angle)))
        return np.column_stack((z[:, :2], dirs*z[:, 2:3])), dirs

    def loss(self, raw: A, target: float, w: float) -> tuple[float, A]:
        z = raw.reshape(-1, 4)
        x, dirs = self.points(z)
        ds = x[self.i]-x[self.j]
        diameter = np.maximum(0., np.einsum("ij,ij->i", ds, ds)-1.)
        delta = x[::2]-x[1::2]
        short = np.minimum(0., np.einsum("ij,ij->i", delta, delta)-target)
        norm = np.einsum("ij,ij->i", x, x)
        outside = np.maximum(0., norm-self.r)
        contact = np.maximum(0., norm[:, None]+self.r-2*x[:, :2]@self.p.T-1.)
        own = np.maximum(0., x[self.tags, :2]@self.p.T -
                         (x[self.tags, :2]*self.v).sum(axis=1)[:, None])
        own[np.arange(2*self.q), self.owners] = 0.
        low = np.minimum(0., z[:, 2]-G)
        angles = z[:, 3]+self.phase
        order = np.maximum(0., -np.diff(angles, append=angles[0]+self.total))
        start = z[::6, 3]
        cap = np.maximum(0., np.roll(start, -1)-start+self.total/self.q-TAU)
        constraints = (diameter, outside, contact, own, low, order, cap)
        value = float((w*sum(np.sum(v*v) for v in constraints)+short@short)/4)
        grad = x*(outside+contact.sum(axis=1))[:, None]
        grad[:, :2] -= contact@self.p
        grad[self.tags, :2] += .5*(own@self.p-own.sum(axis=1)[:, None]*self.v)
        active = diameter > 0.
        a, b = self.i[active], self.j[active]
        vec = ds[active]*diameter[active, None]
        for k in range(4):
            grad[:, k] += np.bincount(a, vec[:, k], self.n)-np.bincount(b, vec[:, k], self.n)
        grad *= w
        grad[::2] += short[:, None]*delta
        grad[1::2] -= short[:, None]*delta
        angular = grad[:, 3]*x[:, 2]-grad[:, 2]*x[:, 3]
        angular += .5*w*(order-np.roll(order, 1))
        angular[::6] += .5*w*(np.roll(cap, 1)-cap)
        return value, np.column_stack((grad[:, :2], (grad[:, 2:]*dirs).sum(axis=1)+.5*w*low,
                                        angular)).ravel()

    def repair(self, z: A) -> A:
        """Repair angular gaps and owner cones, then contract toward a feasible baseline."""
        z = z.copy()
        angles = z[:, 3]+self.phase
        gaps = np.maximum(0., np.diff(angles, append=angles[0]+self.total)).reshape(self.q, 6)
        sizes = gaps.sum(axis=1)
        bound = TAU-8*EPS
        gaps *= np.minimum(1., bound/np.maximum(sizes, EPS))[:, None]
        sizes = gaps.sum(axis=1)
        extra = self.total-sizes.sum()
        if extra > 0.:
            slack = bound-sizes
            gaps[:, -1] += extra*slack/slack.sum()
        else:
            gaps *= self.total/sizes.sum()
        gaps = (1.-EPS)*gaps+EPS*self.total/self.n
        z[:, 3] = angles[0]+np.r_[0., np.cumsum(gaps.ravel()[:-1])]-self.phase
        pts = z[self.tags, :2]
        for k, (p, j) in enumerate(zip(pts, self.owners)):
            if np.argmax(self.p@p) != j:
                rays = self.p[j]+self.p[np.arange(3) != j]
                rays /= np.linalg.norm(rays, axis=1)[:, None]
                candidates = np.maximum(rays@p, 0.)[:, None]*rays
                pts[k] = candidates[np.argmin(np.sum((candidates-p)**2, axis=1))]
        z[self.tags, :2] = pts + EPS*self.v
        z[:, 2] = np.maximum(z[:, 2], G+EPS)
        base = z.copy()
        base[:, :2] = 0.
        base[:, 2] = .28
        x, _ = self.points(z)
        b, _ = self.points(base)
        contacts4 = np.pad(self.p, ((0, 0), (0, 2)))
        origins = np.concatenate((b, (b[:, None]-contacts4).reshape(-1, 4), b[self.i]-b[self.j]))
        ends = np.concatenate((x, (x[:, None]-contacts4).reshape(-1, 4), x[self.i]-x[self.j]))
        lim = np.r_[np.full(self.n, self.r-EPS), np.full(3*self.n+len(self.i), 1.-EPS)]
        excess = np.einsum("ij,ij->i", ends, ends) > lim
        if np.any(excess):
            u = origins[excess]
            d = ends[excess]-u
            a = np.einsum("ij,ij->i", d, d)
            bdot = np.einsum("ij,ij->i", u, d)
            c = lim[excess]-np.einsum("ij,ij->i", u, u)
            lam = (1.-EPS)*np.min(c/(np.sqrt(bdot*bdot+a*c)+bdot))
            z[:, :3] = base[:, :3]+lam*(z[:, :3]-base[:, :3])
        return z

    def replay(self, z: A) -> tuple[float, float]:
        """Actual minimum length and worst positive constraint violation."""
        x, _ = self.points(z)
        u = z[:, 3]+self.phase
        a = u[::6]
        owner = z[self.tags, :2] @ self.p.T
        chosen = owner[np.arange(len(self.tags)), self.owners]
        norm = np.sum(x*x, axis=1)
        ct = self.p[:, None]-self.p
        violations = [
            G-z[:, 2], norm-self.r, np.sum((x[self.i]-x[self.j])**2, axis=1)-1.,
            norm[:, None]+self.r-2*x[:, :2]@self.p.T-1.,
            np.sum(ct*ct, axis=2)-1., owner-chosen[:, None],
            -np.diff(u, append=u[0]+self.total),
            np.diff(a, append=a[0]+self.total)-TAU,
        ]
        if (min(np.diff(u)[::2]) <= 0. or max(violations[-1]) >= 0. or
                not np.isfinite(z).all()):
            return 0., float("inf")
        err = max(0., *(float(e.max()) for e in violations))
        return float(np.linalg.norm(x[::2]-x[1::2], axis=1).min()), err


def pattern(q: int, k: int, seed: int) -> I:
    i = np.arange(q)
    rng = np.random.default_rng(seed ^ 735137)
    return (0*i, i%2, i%3, (i//2)%3, 1+i%2, (i+1)%3,
            rng.integers(0, 3, q), rng.permutation(i%3))[k]


def optimize(c: Cycle, seed: int, deadline: float) -> tuple[float, float, A]:
    z = c.init(seed)
    witness = c.repair(z)
    best, error = c.replay(witness)

    def loss(raw: A, goal: float, weight: float) -> tuple[float, A]:
        if monotonic() > deadline:
            raise TimeoutError
        return c.loss(raw, goal, weight)

    for step, (w, niter) in enumerate(((1., 380), (8., 360), (40., 450), (80., 450))):
        target = T+.000025 if step == 0 else min(T+.000025, best+(T-best)*(.35 if step == 1 else .12)+.00003)
        ans = minimize(loss, z.ravel(), args=(target*target, w), jac=True, method="L-BFGS-B",
                       options={"maxiter": niter, "maxcor": 15, "ftol": 1e-15, "gtol": 1e-9})
        z = ans.x.reshape(-1, 4)
        repair = c.repair(z)
        score, err = c.replay(repair)
        if err <= 3e-13 and score > best:
            best, error, witness = score, err, repair
        if best >= T+1e-7:
            break
    return best, error, witness


def save(path: Path, c: Cycle, z: A, score: float, error: float) -> None:
    data = dict(q=c.q, r=c.r, shape=c.shape, owners=c.owner.tolist(), minimum=score,
                violation=error, parameters=z.tolist())
    path.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")


def check() -> None:
    rng = np.random.default_rng(42)
    for q in (5, 11):
        c = Cycle(q, .322, "ext", pattern(q, 4, 49))
        z = c.init(12)
        rng.shuffle(z[:, 3])
        z[:, 3] *= 13
        direction = rng.normal(size=z.size)
        _, grad = c.loss(z.ravel(), T*T, 5.)
        hi, _ = c.loss(z.ravel()+1e-6*direction, T*T, 5.)
        lo, _ = c.loss(z.ravel()-1e-6*direction, T*T, 5.)
        assert abs((hi-lo)/2e-6-grad@direction) < 1e-5
        zz = c.repair(z)
        score, err = c.replay(zz)
        assert score > 0 and err <= 3e-13
        a = (zz[:, 3]+c.phase)[::6]
        increments = np.diff(a, append=a[0]+c.total)
        assert np.all(increments < TAU) and abs(increments.sum()/TAU-(q-1)) < 1e-12
        bad = zz.copy()
        bad[-1, 3] = zz[0, 3]+c.total-c.phase[-1]+.01
        assert c.replay(bad)[1] >= .0099
    print("directional gradients, repaired winding and wrong-wrap rejection: OK")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--seconds", type=float, default=1700.)
    args = parser.parse_args()
    if args.check:
        check()
        return
    if args.replay:
        d = json.loads(args.replay.read_text())
        c = Cycle(d["q"], d["r"], d["shape"], np.array(d["owners"], dtype=np.int64))
        score, err = c.replay(np.array(d["parameters"], dtype=np.float64))
        print(f"q={c.q} r={c.r:.12g} {c.shape}: min={score:.12f}, violation={err:.2g}")
        if err > 3e-13 or abs(score-d["minimum"]) > 3e-13:
            raise SystemExit(1)
        return
    start = monotonic()
    overall = 0.
    with (HERE/"starts.csv").open("w") as f:
        rows = csv.writer(f)
        rows.writerow(("q", "r", "shape", "start", "seed", "owners", "minimum", "violation", "seconds"))
        for q in (5, 7, 9, 11):
            for j, r in enumerate(RADII):
                for shape in ("eq", "ext"):
                    cell = 0.
                    for k in range(8):
                        seed = 19373+1000*q+100*j+10*(shape == "ext")+k
                        c = Cycle(q, r, shape, pattern(q, k, seed))
                        tick = monotonic()
                        try:
                            score, err, witness = optimize(c, seed, start+args.seconds)
                        except TimeoutError:
                            print("Time limit; see completed starts.", flush=True)
                            return
                        rows.writerow((q, f"{r:.12g}", shape, k, seed, "".join(map(str, c.owner)),
                                       f"{score:.12f}", f"{err:.3g}", f"{monotonic()-tick:.3f}"))
                        f.flush()
                        if score > overall:
                            overall = score
                            save(HERE/"best.json", c, witness, score, err)
                        cell = max(cell, score)
                        if score >= T-1e-12 and err <= 3e-13:
                            save(HERE/"witness.json", c, witness, score, err)
                            if score >= T+1e-7:
                                print("Numerical witness", q, r, shape, k, score, err, flush=True)
                                return
                    print(q, f"{r:.12g}", shape, f"{cell:.12f}", f"{monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
