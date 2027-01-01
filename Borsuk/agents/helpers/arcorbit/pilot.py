"""Finite Q pilot. Optimizer and independent floating-point replay."""
import argparse
import json
from itertools import combinations
from math import acos, cos, pi, sin, sqrt
from pathlib import Path
from typing import TypedDict

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
I = NDArray[np.intp]
T = .9999
TURN = 2*pi
WIDTH = 179.5*pi/180
PAD = 1.e-7
SHAPES = {"extreme": (.322, .300), "equilateral": (1/3, .285)}
HERE = Path(__file__).parent


class Replay(TypedDict):
    feasible: bool
    strict: bool
    greedy: bool
    near_greedy_ties: int
    blocked_free: int
    blocked_owner: int
    min_edge: float
    max_distance: float
    ball_sq_slack: float
    height_slack: float
    owner_slack: float
    angle_slack_rad: float


class Row(TypedDict):
    shape: str
    m: int
    seed: int
    loss: float
    owners: list[int]
    polar: list[list[float]]
    warm_polar: list[list[float]]
    replay: Replay
    iterations: int
    status: int


def contacts(shape: str) -> A:
    r, _ = SHAPES[shape]
    a = acos(1-1/(2*r)) if shape == "extreme" else 2*pi/3
    return sqrt(r)*np.array([[1., 0.], [cos(a), sin(a)], [cos(a), -sin(a)]])


def replay(shape: str, m: int, polar: list[list[float]], owners: list[int]) -> Replay:
    r, g = SHAPES[shape]
    p = contacts(shape)
    z = np.asarray(polar)
    x, y, h, t = z.T
    x4 = np.column_stack((x, y, h*np.cos(t), h*np.sin(t)))
    a, b = t[:2*m+2].reshape(-1, 2).T
    e, f = t[2*m+2:].reshape(-1, 2).T
    s = np.r_[0., b]
    seams = [a-s[:-1], b-a, WIDTH-np.diff(s), e-b[1:], f-e, s[:m]+TURN-f,
             np.diff(e), np.diff(f), f[:-1]-s[3:]]
    angle_slack = float(min(np.min(v) for v in seams))
    scores = z[:, :2] @ p.T
    labels = scores.argmax(axis=1)
    owner_slack = min(float(scores[k, owner]-scores[k, j])
                      for k, owner in enumerate(np.repeat(owners, 2), 2*m+2)
                      for j in range(3) if j != owner)
    dx = x4[::2]-x4[1::2]
    min_edge = float(np.min(np.linalg.norm(dx, axis=1)))
    n = len(z)
    site_pairs = [(i, j, float(np.linalg.norm(x4[i]-x4[j])))
                  for i, j in combinations(range(n), 2)]
    pc = np.column_stack((p, np.zeros((3, 2))))
    max_distance = max(max(d for _, _, d in site_pairs),
                       float(np.max(np.linalg.norm(x4[:, None]-pc[None, :], axis=2))))
    ball_sq_slack = r-float(np.max(np.sum(x4*x4, axis=1)))
    height_slack = float(np.min(h))-g
    angular_strict = all(float(np.min(v)) > 0 for v in (b-a, f-e, s[:m]+TURN-f))
    feasible = (angular_strict and angle_slack >= 0 and owner_slack > 0 and ball_sq_slack >= 0
                and height_slack >= 0 and max_distance <= 1
                and float(np.max(np.linalg.norm(pc[:, None]-pc[None, :], axis=2))) <= 1+1.e-14)
    strict = feasible and min_edge > T

    # Count per interval, scanning all site pairs, not just designated ones.
    # Snap a wrapped left-endpoint tie to zero; right-endpoint ties are excluded.
    near = 0
    def blocked(intervals: list[tuple[float, float]], same: bool) -> int:
        nonlocal near
        result = 0
        for start, end in intervals:
            span = end-start
            delta = np.mod(t-start, TURN)
            delta = np.where(TURN-delta <= 1.e-12, 0., delta)
            inside = (delta < span) & (np.abs(delta-span) > 1.e-12)
            for i, j, d in site_pairs:
                if d <= T or (same and labels[i] != labels[j]):
                    continue
                ties = (np.abs(delta[[i, j]]) <= 1.e-12) | (np.abs(delta[[i, j]]-span) <= 1.e-12)
                if np.any(ties) and all(inside[k] or ties[q] for q, k in enumerate((i,j))):
                    near += 1
                result += int(inside[i] and inside[j])
        return result

    bf = blocked(list(zip(s[:-1], b)), False)
    bo = blocked(list(zip(b[1:], f)), True)
    return dict(feasible=feasible, strict=strict, greedy=strict and bf==0 and bo==0,
                near_greedy_ties=near, blocked_free=bf, blocked_owner=bo,
                min_edge=min_edge, max_distance=max_distance, ball_sq_slack=ball_sq_slack,
                height_slack=height_slack, owner_slack=owner_slack, angle_slack_rad=angle_slack)


class Cell:
    def __init__(self, shape: str, m: int) -> None:
        self.shape = shape
        self.r, self.g = SHAPES[shape]
        self.m = m
        self.n = 4*m+2
        self.p = contacts(shape)
        self.i, self.j = np.triu_indices(self.n, 1)
        self.nd = len(self.i)
        pairs = self.n//2
        pair_index = np.zeros((self.n, self.n), dtype=np.intp)
        pair_index[self.i, self.j] = np.arange(self.nd)
        self.edges = pair_index[np.arange(0, self.n, 2), np.arange(1, self.n, 2)]
        self.a = np.arange(0, 2*m+2, 2)
        self.b = self.a+1
        self.e = np.arange(2*m+2, self.n, 2)
        self.f = self.e+1
        angles = []
        constants = []
        def add(i: int, j: int, c: float = 0.) -> None:
            v = np.zeros(self.n)
            if i >= 0:
                v[i] += 1.
            if j >= 0:
                v[j] -= 1.
            angles.append(v)
            constants.append(c)
        s = np.r_[-1, self.b]
        for k in range(m+1):
            add(self.a[k], s[k])
            add(self.b[k], self.a[k])
            add(s[k], self.b[k], WIDTH)
        for k in range(m):
            add(self.e[k], self.b[k+1])
            add(self.f[k], self.e[k])
            add(s[k], self.f[k], TURN)
            if k+1 < m:
                add(self.e[k+1], self.e[k])
                add(self.f[k+1], self.f[k])
                add(self.f[k], s[k+3])
        self.ang = np.array(angles)
        self.const = np.array(constants)
        self.no = 4*m
        self.ng = self.nd+5*self.n+self.no+len(angles)
        self.jac = np.zeros((self.ng+pairs, 4*self.n+1))
        self.ii = 4*self.i[:, None]+np.arange(4)
        self.jj = 4*self.j[:, None]+np.arange(4)
        self.dr = np.arange(self.nd)[:, None]
        site = 4*np.arange(self.n)[:, None]+np.arange(3)
        self.site = site
        d = self.nd
        n = self.n
        self.jac[d+4*n+np.arange(n), site[:, 2]] = 1.
        self.jac[d+5*n+self.no:self.ng, 3:-1:4] = self.ang
        self.jac[self.ng:, -1] = -1.
        self.owner = np.zeros(m, dtype=np.intp)
        self.own_sites = np.repeat(np.arange(2*m+2, self.n), 2)
        self.owner_diff = np.zeros((self.no, 2))

    def set_owners(self, owner: I) -> None:
        self.owner = owner
        self.owner_diff = np.array([self.p[o]-self.p[j] for o in np.repeat(owner, 2)
                                    for j in range(3) if j != o])
        self.jac[self.nd+5*self.n+np.arange(self.no)[:, None],
                 self.site[self.own_sites, :2]] = self.owner_diff

    def initial(self, seed: int) -> tuple[A, A]:
        rng = np.random.default_rng(seed+100*self.m)
        m = self.m
        owner = np.array([
            np.zeros(m, dtype=np.intp), np.ones(m, dtype=np.intp),
            np.arange(m)%3, (-np.arange(m))%3,
            np.arange(m)%2, 1+np.arange(m)%2,
            rng.integers(0, 3, m), rng.integers(0, 3, m),
        ])[seed]
        self.set_owners(owner)
        z = np.zeros((self.n, 4))
        w = rng.uniform(98., 108.)
        seam = np.r_[0., np.cumsum(rng.uniform(w-4., w+4., m+1))]
        z[self.a, 3] = seam[:-1]+rng.uniform(1., 8., m+1)
        z[self.b, 3] = seam[1:]
        z[self.e, 3] = seam[2:]+rng.uniform(1., 9., m)
        z[self.f, 3] = seam[:m]+rng.uniform(346., 356., m)
        z[:, 3] *= pi/180.
        z[2*m+2:, :2] = .08*self.p[np.repeat(owner, 2)]
        z[:, 2] = self.g+.03
        safe = np.r_[z.ravel(), .1]
        z[:, :2] += rng.uniform(-.24, .24, (self.n, 2))
        z[:, 2] = rng.uniform(self.g+.04, .55, self.n)
        return np.r_[z.ravel(), T*T], safe

    def constraints(self, z: A) -> tuple[A, A]:
        q = z[:-1].reshape(self.n, 4)
        xy, h, t = q[:, :2], q[:, 2], q[:, 3]
        dirs = np.column_stack((np.cos(t), np.sin(t)))
        transverse = h[:, None]*dirs
        xp = np.column_stack((xy, transverse))
        dx = xp[self.i]-xp[self.j]
        ds = np.einsum("ij,ij->i", dx, dx)
        n2 = np.einsum("ij,ij->i", q[:, :3], q[:, :3])
        owner = np.einsum("ij,ij->i", xy[self.own_sites], self.owner_diff)
        c = np.r_[1.-ds, self.r-n2, (1.-self.r-n2[:, None]+2.*xy@self.p.T).ravel(),
                  h-self.g, owner, self.const+self.ang@t, ds[self.edges]-z[-1]]
        jac = self.jac
        for cols, k, sign in ((self.ii, self.i, -2.), (self.jj, self.j, 2.)):
            u, v = dx[:, 2], dx[:, 3]
            d = dirs[k]
            tr = transverse[k]
            jac[self.dr, cols] = sign*np.column_stack((dx[:, :2], u*d[:, 0]+v*d[:, 1],
                                                       -u*tr[:, 1]+v*tr[:, 0]))
        i = self.nd
        n = self.n
        jac[i+np.arange(n)[:, None], self.site] = -2.*q[:, :3]
        deriv = np.column_stack((np.tile(self.p, (n, 1)), np.zeros(3*n)))
        jac[i+n+np.arange(3*n)[:, None], np.repeat(self.site, 3, axis=0)] = (
            2.*(deriv-np.repeat(q[:, :3], 3, axis=0)))
        jac[self.ng:, :-1] = -jac[self.edges, :-1]
        return c, jac

    def solve(self, seed: int) -> Row:
        start, safe = self.initial(seed)
        start[-1] = (T+2.e-5)**2
        def penalty(v: A) -> tuple[float, A]:
            c, jac = self.constraints(np.r_[v, start[-1]])
            bad = np.minimum(c-PAD, 0.)
            return float(bad@bad), 2.*(bad@jac[:, :-1])

        warm = minimize(penalty, start[:-1], jac=True, method="L-BFGS-B",
                        options={"maxiter": 800, "ftol": 1.e-17, "gtol": 1.e-10})
        best_loss = float(warm.fun)
        v = np.r_[warm.x, start[-1]]
        best = safe.copy()
        best_edge = 0.
        def consider(z: A) -> None:
            nonlocal best, best_edge
            c, _ = self.constraints(z)
            if np.min(c[:self.ng]) < 0:
                return
            edge = float(np.min(c[self.ng:])+z[-1])
            if edge > best_edge:
                best = z.copy()
                best_edge = edge
        consider(safe)
        consider(v)
        c, _ = self.constraints(v)
        v[-1] += float(np.min(c[self.ng:]))-1.e-5

        grad = np.zeros(len(v))
        grad[-1] = -1.
        bound: list[tuple[float | None, float | None]] = [(None, None)]*(len(v)-1)+[(0., 1.)]
        def val(w: A) -> A:
            return self.constraints(w)[0]-PAD
        def jac(w: A) -> A:
            return self.constraints(w)[1].copy()
        opt = minimize(lambda w: -w[-1], v, jac=lambda _: grad, method="SLSQP",
                       bounds=bound, constraints={"type": "ineq", "fun": val, "jac": jac},
                       callback=consider, options={"maxiter": 260, "ftol": 1.e-11})
        consider(opt.x)
        polar = best[:-1].reshape(self.n, 4).tolist()
        owners = self.owner.tolist()
        return dict(shape=self.shape, m=self.m, seed=seed, loss=best_loss, owners=owners,
                    polar=polar, warm_polar=warm.x.reshape(self.n, 4).tolist(),
                    replay=replay(self.shape, self.m, polar, owners),
                    iterations=int(opt.nit), status=int(opt.status))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="replay all stored geometries")
    parser.add_argument("--gradient", action="store_true", help="check the analytic Jacobian")
    parser.add_argument("--attempts", type=int, default=8, choices=range(1, 9))
    args = parser.parse_args()
    output = HERE/"attempts.jsonl"
    if args.gradient:
        for shape in SHAPES:
            obj = Cell(shape, 3)
            z, _ = obj.initial(6)
            _, jac = obj.constraints(z)
            jac = jac.copy()
            v = np.random.default_rng(42).standard_normal(len(z))
            plus, _ = obj.constraints(z+1.e-6*v)
            minus, _ = obj.constraints(z-1.e-6*v)
            error = float(np.max(np.abs((plus-minus)/2.e-6-jac@v)))
            print(shape, "Jacobian maximum directional error", error)
            assert error < 1.e-7
        return
    if args.check:
        rows: list[Row] = [json.loads(line) for line in output.read_text().splitlines()]
        for row in rows:
            cell = Cell(row["shape"], row["m"])
            cell.set_owners(np.array(row["owners"], dtype=np.intp))
            warm = np.r_[np.array(row["warm_polar"]).ravel(), (T+2.e-5)**2]
            c, _ = cell.constraints(warm)
            bad = np.minimum(c-PAD, 0.)
            assert abs(float(bad@bad)-row["loss"]) <= 1.e-12
            expected = row["replay"]
            actual = replay(row["shape"], row["m"], row["polar"], row["owners"])
            for key, value in actual.items():
                assert abs(value-expected[key]) <= 1.e-12, (row["shape"], row["m"], row["seed"], key)
        for m in (3, 5, 7):
            for shape in SHAPES:
                cell = [r for r in rows if r["m"] == m and r["shape"] == shape]
                good = [r for r in cell if r["replay"]["feasible"]]
                best = max(good, key=lambda r: r["replay"]["min_edge"], default=None)
                length = best["replay"]["min_edge"] if best else float("nan")
                print(f"{m} {shape:11} n={len(cell):2} geom={len(good):2} "
                      f"converged={sum(r['status']==0 for r in cell)} seed={best['seed'] if best else '-'} "
                      f"best={length:.12f} best_loss={min((r['loss'] for r in cell), default=float('nan')):.6e} "
                      f"strict={sum(r['replay']['strict'] for r in cell)} "
                      f"greedy={sum(r['replay']['greedy'] for r in cell)}")
        return
    with output.open("w") as f:
        # Interleave cells so that an interrupted pilot covers both shapes and all m.
        for seed in range(args.attempts):
            for m in (3, 5, 7):
                for shape in SHAPES:
                    row = Cell(shape, m).solve(seed)
                    f.write(json.dumps(row, separators=(",", ":"), allow_nan=False)+"\n")
                    f.flush()
                    print(m, shape, seed, f"{row['loss']:.5g}",
                          f"{row['replay']['min_edge']:.9f}", row['replay']['strict'],
                          row['iterations'], flush=True)


if __name__ == "__main__":
    main()
