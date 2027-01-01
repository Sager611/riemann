"""Fit a buffered endpoint cover on the manifold of exact equal-length pairs."""
from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from pathlib import Path
from time import monotonic

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import OptimizeWarning, linprog, minimize
from scipy.sparse import csc_matrix
from warnings import catch_warnings, filterwarnings

A = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
R, G, W = 1/3, .285, np.deg2rad(120.04)
CAP_PAD, H_PAD, ANG_PAD = 2.e-8, 2.e-8, np.deg2rad(.00004)
CONTACT = np.array([[1/np.sqrt(3), 0.], [-1/(2*np.sqrt(3)), .5], [-1/(2*np.sqrt(3)), -.5]])
EPS = 1.e-10


def sq(x: A) -> A:
    return np.einsum("...i,...i->...", x, x)


class Fit:
    def __init__(self, m: int, word: str) -> None:
        self.m, self.word, self.n = m, word, 2*m
        self.i, self.j = np.triu_indices(2*m, 1)
        keep = self.i//2 != self.j//2
        self.i, self.j = self.i[keep], self.j[keep]
        edges: list[tuple[int, int, float]] = []
        a = np.arange(0, 2*m, 2)
        b = a+1
        self.partitions = np.linspace(0., 120., m//2+1)
        if not word:
            h = np.deg2rad(240/m)
            self.ref = np.column_stack((h*np.arange(1, m+1)+np.deg2rad(.006),
                                        W+h*np.arange(m)-np.deg2rad(.006))).ravel()
            edges.extend([(1, self.n, W), (self.n, int(a[-1]), -np.deg2rad(240.))])
            edges.extend((int(i), int(j), 0.) for i, j in zip(a[:-1], a[1:], strict=True))
            edges.extend((int(i), int(j), W) for i, j in zip(b[1:], a[:-1], strict=True))
        else:
            windows = np.deg2rad(np.array([
                (self.partitions[j]+120*k, self.partitions[j+1]+120*k)
                for j, omit in enumerate(word) for k in range(3) if k != int(omit)
            ]))
            self.ref = (np.column_stack((windows[:, 1], windows[:, 0]+W))
                        +np.deg2rad([.006, -.006])).ravel()
            for aa, bb, (p, q) in zip(a, b, windows, strict=True):
                edges.extend([(self.n, int(aa), -q), (int(bb), self.n, p+W)])
        edges.extend((int(i), int(j), 0.) for i, j in zip(a, b, strict=True))
        edges.extend((int(i), int(j), W) for i, j in zip(b, a, strict=True))
        self.ii = np.array([e[0] for e in edges])
        self.jj = np.array([e[1] for e in edges])
        self.c = np.array([e[2] for e in edges])

    def init(self, source: A, rng: np.random.Generator, run: int) -> A:
        targets = self.ref.reshape(-1, 2)
        src = source[:, :, 3]
        diff = (src[None]-targets[:, None]+np.pi)%(2*np.pi)-np.pi
        scores = sq(diff)
        if run in (1, 3, 5, 7):
            scores += rng.uniform(0., .035, scores.shape)
        q = source[scores.argmin(axis=1)].reshape(-1, 4).copy()
        if run != 0:
            q[:, :2] += rng.normal(0., .014, (self.n, 2))
            q[:, 2] += rng.normal(0., .007, self.n)
        t = self.ref
        return np.column_stack((q[:, :2], q[:, 2]*np.cos(t), q[:, 2]*np.sin(t))).ravel()

    def cart(self, z: A, target: float) -> tuple[A, A, A]:
        q = z.reshape(-1, 4)
        d = q[1::2]-q[::2]
        norm = np.sqrt(sq(d)+1.e-40)
        unit = d/norm[:, None]
        center = (q[::2]+q[1::2])/2
        p = np.empty_like(q)
        p[::2], p[1::2] = center-(target/2)*unit, center+(target/2)*unit
        return p, unit, norm

    def data(self, p: A) -> tuple[A, A, A, A, A, A, A]:
        n2 = sq(p)
        d = p[self.i]-p[self.j]
        h = np.sqrt(sq(p[:, 2:])+1.e-40)
        t = np.arctan2(p[:, 3], p[:, 2])
        t += 2*np.pi*np.rint((self.ref-t)/(2*np.pi))
        tt = np.r_[t, 0.]
        ang = self.c-tt[self.ii]+tt[self.jj]
        return n2, d, h, t, ang, sq(d), n2[:, None]+R-2*p[:, :2]@CONTACT.T

    def loss(self, z: A, target: float, weight: float) -> tuple[float, A]:
        p, unit, norm = self.cart(z, target)
        n2, d, h, _, ang, d2, contacts = self.data(p)
        n2 = np.maximum(n2-R+CAP_PAD, 0.)
        over = np.maximum(d2-1+CAP_PAD, 0.)
        ct = np.maximum(contacts-1+CAP_PAD, 0.)
        low = np.maximum(G+H_PAD-h, 0.)
        bad = np.maximum(ANG_PAD-ang, 0.)
        value = (sq(n2)+sq(over)+np.sum(ct**2))/4+(sq(low)+weight*sq(bad))/2
        g = p*(n2+ct.sum(axis=1))[:, None]
        g[:, :2] -= ct@CONTACT
        moves = over[:, None]*d
        for k in range(4):
            g[:, k] += (np.bincount(self.i, moves[:, k], minlength=self.n)
                        -np.bincount(self.j, moves[:, k], minlength=self.n))
        angular = weight*(np.bincount(self.ii, bad, minlength=self.n+1)
                          -np.bincount(self.jj, bad, minlength=self.n+1))[:self.n]
        g[:, 2:] -= (low/h)[:, None]*p[:, 2:]
        g[:, 2:] += (angular/(h*h))[:, None]*np.column_stack((-p[:, 3], p[:, 2]))
        total = (g[::2]+g[1::2])/2
        delta = g[1::2]-g[::2]
        diff = (delta-np.einsum("ij,ij->i", delta, unit)[:, None]*unit)*(target/(2*norm[:, None]))
        g[::2], g[1::2] = total-diff, total+diff
        return float(value), g.ravel()

    def replay(self, z: A, target: float) -> tuple[float, tuple[float, ...], A]:
        p, _, norm = self.cart(z, target)
        n2, _, h, t, ang, d2, ct = self.data(p)
        slacks = (R-float(n2.max()), 1-float(d2.max()), 1-float(ct.max()),
                  float(h.min())-G, float(ang.min()))
        score = min(slacks) if norm.min() > .1 else -1.
        return score, slacks, np.rad2deg(t)

    def polish(self, start: A, limit: int, callback: Callable[[A], None],
               linear_steps: int, equal: bool = True) -> tuple[A, float, str]:
        """Maximize the common squared length from the same restart."""
        n = self.n
        a, b = np.arange(0, n, 2), np.arange(1, n, 2)
        xi = np.arange(n)[:, None]*4+np.arange(4)[None, :]
        ri = np.arange(len(self.i))[:, None]
        rg = np.arange(n)[:, None]
        rc = np.arange(3*n)[:, None]
        ra = np.arange(len(self.ii))
        one = np.zeros(4*n+1)
        one[-1] = 1.
        p0 = self.cart(start, 1.)[0] if equal else start.reshape(-1, 4)

        def cons(z: A) -> A:
            p = z[:-1].reshape(-1, 4)
            n2, _, h, _, ang, d2, ct = self.data(p)
            settled = np.r_[R-CAP_PAD-n2, 1-CAP_PAD-d2, (1-CAP_PAD-ct).ravel(),
                            h-G-H_PAD, ang-ANG_PAD]
            return settled if equal else np.r_[settled, eq(z), 1-CAP_PAD-sq(p[a]-p[b])]

        def cj(z: A) -> A:
            p = z[:-1].reshape(-1, 4)
            _, d, h, _, _, _, _ = self.data(p)
            j1 = np.zeros((n, 4*n+1))
            j1[rg, xi] = -2*p
            j2 = np.zeros((len(self.i), 4*n+1))
            j2[ri, xi[self.i]] = -2*d
            j2[ri, xi[self.j]] = 2*d
            j3 = np.zeros((3*n, 4*n+1))
            c = np.broadcast_to(p[:, None, :], (n, 3, 4)).copy()
            c[:, :, :2] -= CONTACT
            j3[rc, np.repeat(xi, 3, axis=0)] = -2*c.reshape(-1, 4)
            j4 = np.zeros_like(j1)
            j4[rg, xi[:, 2:]] = p[:, 2:]/h[:, None]
            j5 = np.zeros((len(ra), 4*n+1))
            at = np.column_stack((-p[:, 3], p[:, 2]))/(h*h)[:, None]
            for k, s in ((self.ii, -1), (self.jj, 1)):
                mask = k < n
                j5[ra[mask, None], xi[k[mask], 2:]] += s*at[k[mask]]
            settled = np.vstack((j1, j2, j3, j4, j5))
            if equal:
                return settled
            jac = ej(z)
            return np.vstack((settled, jac, -jac-one))

        def eq(z: A) -> A:
            p = z[:-1].reshape(-1, 4)
            return sq(p[a]-p[b])-z[-1]

        def ej(z: A) -> A:
            p = z[:-1].reshape(-1, 4)
            j = np.zeros((self.m, 4*n+1))
            j[:, -1] = -1.
            rows = np.arange(self.m)[:, None]
            j[rows, xi[a]] = 2*(p[a]-p[b])
            j[rows, xi[b]] = -2*(p[a]-p[b])
            return j

        initial = np.r_[p0.ravel(), 1. if equal else min(1., float(sq(p0[a]-p0[b]).min()))]
        if linear_steps:
            radius = .008

            def violation(z: A) -> float:
                return max(0., -float(cons(z).min()), float(np.abs(eq(z)).max()))

            for _ in range(linear_steps):
                if radius < 2.e-8:
                    break
                callback(initial)
                c, e = cons(initial), eq(initial)
                ec = ej(initial)
                matrix = np.vstack((-cj(initial), ec, -ec))
                mat = csc_matrix(np.column_stack((matrix, -np.ones(len(matrix)))))
                with catch_warnings():
                    filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options detected")
                    lp = linprog(np.r_[-one, 80.], A_ub=mat, b_ub=np.r_[c, -e, e],
                                 bounds=[(-radius, radius)]*(4*n)+
                                 [(-radius, min(radius, 1.-initial[-1])), (0., None)],
                                 method="highs", options={"threads": 1})
                if not lp.success:
                    radius /= 2.
                    continue
                new = initial+lp.x[:-1]
                penalty = 80.*violation(initial)
                before = -initial[-1]+penalty
                after = -new[-1]+80.*violation(new)
                if after < before-1.e-12:
                    initial = new
                    if before-after > .5*(penalty-lp.fun):
                        radius = min(radius*1.35, .02)
                else:
                    radius /= 2.
            callback(initial)

        constraints = [{"type": "ineq", "fun": cons, "jac": cj}]
        if equal:
            constraints.append({"type": "eq", "fun": eq, "jac": ej})
        res = minimize(lambda z: (-float(z[-1]), -one), initial,
                       jac=True, method="SLSQP", bounds=[(-.65, .65)]*(4*n)+[(.9, 1.)],
                       constraints=constraints, callback=callback,
                       options={"maxiter": limit, "ftol": 1.e-12})
        return res.x[:-1], float(np.sqrt(res.x[-1])), str(res.message)

    def save(self, z: A, target: float, run: int, name: str, normalize: bool = True) -> None:
        p = self.cart(z, target)[0] if normalize else z.reshape(-1, 4)
        degrees = np.rad2deg(self.data(p)[3])
        row = dict(target=f"{target:.9f}", omission_word=self.word, normalize=normalize,
                   partitions_deg=self.partitions.tolist() if self.word else [],
                   approx_bearings_deg=np.round(degrees, 10).tolist(),
                   raw=np.round(p, 15).tolist(), restart=run)
        path = ROOT/name
        path.write_text(json.dumps(row, indent=1)+"\n")


def seeds() -> A:
    cover = json.loads((ROOT.parent/"arcrcover/witness.json").read_text())
    ext = json.loads((ROOT.parent/"arcrext/best.json").read_text())
    out = [np.array(cover["sites"], dtype=float).reshape(-1, 2, 4)]
    out.extend(np.array(row["sites"], dtype=float).reshape(-1, 2, 4)
               for row in ext if row["r"] == R)
    all_rows = np.concatenate(out)
    all_rows[:, :, 3] = np.deg2rad(all_rows[:, :, 3])
    return all_rows


class Stop(Exception):
    pass


def search(seconds: float, iters: int, restarts: int, linear_steps: int, focus: int) -> None:
    begin = monotonic()
    rng = np.random.default_rng(87322)
    source = seeds()
    subthreshold = 0.
    carries: dict[int, A] = {}
    polish: list[tuple[float, int, Fit, A]] = []
    for restart in range(restarts):
        for m in (24, 32):
            if monotonic()-begin >= seconds:
                return
            n = m//2
            words = ("", "", "2"*(n//2)+"1"*(n-n//2), "", "2"*(n//2)+"0"*(n-n//2),
                     "", "2"*(n//3)+"0"*(n//3)+"1"*(n-2*(n//3)), "")
            fit = Fit(m, words[restart])
            z = fit.init(source, rng, restart)
            if restart in (1, 5) and m in carries:
                z = carries[m].copy()
                if restart == 5:
                    z += rng.normal(0., .008, z.shape)
            h = rng.normal(size=z.shape)
            h /= np.linalg.norm(h)
            assert abs((fit.loss(z+EPS**.5*h, 1., .2)[0]-
                        fit.loss(z-EPS**.5*h, 1., .2)[0])/(2*EPS**.5)-
                       fit.loss(z, 1., .2)[1]@h) < 1.e-5
            calls = 0

            def check(zz: A) -> None:
                nonlocal calls
                calls += 1
                if monotonic()-begin >= seconds:
                    raise Stop
                if calls % 40:
                    return
                value, slacks, _ = fit.replay(zz, 1.)
                if value > 1.e-9:
                    fit.save(zz, 1., restart, "witness.json")
                    print(f"UNIT {m=} {restart=} {slacks=}", flush=True)
                    raise Stop

            try:
                for weight in (.2, .8):
                    res = minimize(fit.loss, z, args=(1., weight), jac=True, method="L-BFGS-B",
                                   callback=check, options={"maxiter": iters, "ftol": 1.e-22,
                                                            "gtol": 1.e-12, "maxcor": 24})
                    z = res.x
                    calls = 39
                    check(z)
                    print(f"{m=} {restart=} {weight=} iter={res.nit}: {fit.replay(z, 1.)[:2]}", flush=True)
            except Stop:
                return
            polish.append((fit.replay(z, 1.)[0], restart, fit, z))
            if not fit.word:
                carries[m] = z
    for _, restart, fit, z in sorted(polish, key=lambda x: x[0], reverse=True)[:focus]:
        if monotonic()-begin >= seconds:
            return

        def progress(opt: A) -> None:
            nonlocal subthreshold
            if monotonic()-begin >= seconds:
                raise Stop
            point, target = opt[:-1], float(np.sqrt(opt[-1]))
            if fit.replay(point, 1.)[0] > 1.e-9:
                fit.save(point, 1., restart, "witness.json")
                print(f"UNIT polish m={fit.m} {restart=} {fit.replay(point, 1.)[1]}", flush=True)
                raise Stop
            q = min(.999999999, float(np.floor(target*1.e9-2)/1.e9))
            if q > subthreshold and fit.replay(point, q)[0] > 1.e-9:
                if q > .9999:
                    fit.save(point, q, restart, "witness.json")
                    print(f"FALLBACK polish m={fit.m} {restart=} {q=}", flush=True)
                    raise Stop
                else:
                    subthreshold = q
                    fit.save(point, q, restart, "subthreshold.json")

        try:
            point, target, msg = fit.polish(z, 300, progress, linear_steps)
            progress(np.r_[point, target**2])
            print(f"polish m={fit.m} {restart=} {target=:.12f} {msg}", flush=True)
        except Stop:
            return


def relax(path: Path, seconds: float) -> None:
    begin = monotonic()
    row = json.loads(path.read_text())
    z = np.array(row["raw"], dtype=float)
    fit = Fit(len(z)//2, row["omission_word"])
    lower = float(row["target"])
    restart = int(row["restart"])

    def check(opt: A) -> None:
        nonlocal lower
        if monotonic()-begin >= seconds:
            raise Stop
        zz = opt[:-1]
        if fit.replay(zz, 1.)[0] > 1.e-9:
            fit.save(zz, 1., restart, "witness.json")
            print("UNIT after inequality continuation", flush=True)
            raise Stop
        p = zz.reshape(-1, 4)
        n2, _, h, _, ang, d2, contacts = fit.data(p)
        lengths2 = sq(p[::2]-p[1::2])
        slack = min(R-n2.max(), h.min()-G, ang.min(),
                    1-d2.max(), 1-contacts.max(), 1-lengths2.max())
        q = float(np.floor(np.sqrt(min(opt[-1], lengths2.min()))*1.e9-2)/1.e9)
        if slack > 1.e-9 and q > lower:
            lower = q
            fit.save(zz, q, restart, "witness.json" if q > .9999 else "subthreshold.json", False)
            if q > .9999:
                print(f"FALLBACK inequalities {q=}", flush=True)
                raise Stop

    try:
        p, target, msg = fit.polish(z.ravel(), 350, check, 0, False)
        check(np.r_[p, target**2])
        print(f"inequality polish {target=:.12f} {lower=:.9f} {msg}", flush=True)
    except Stop:
        return


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seconds", type=float, default=1600.)
    cli.add_argument("--iterations", type=int, default=3500)
    cli.add_argument("--restarts", type=int, choices=range(1, 9), default=8)
    cli.add_argument("--linear-steps", type=int, default=0)
    cli.add_argument("--focus", type=int, default=16, help="polish only this many best existing starts")
    cli.add_argument("--relaxed-from", type=Path, help="continue the same fit without equal lengths")
    args = cli.parse_args()
    if args.relaxed_from:
        relax(args.relaxed_from, args.seconds)
    else:
        search(args.seconds, args.iterations, args.restarts, args.linear_steps, args.focus)
