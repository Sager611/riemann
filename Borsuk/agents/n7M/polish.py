"""Local LP repair of an iterate; every success still needs exact replay."""

import argparse
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import csr_matrix, eye, hstack, vstack

from fit import Fit, ROOT, TARGET, Vec
from pilot import DP, N, pull


def linearize(f: Fit, x: Vec, near: float) -> tuple[Vec, Vec, float, float]:
    u, rz, bw, rw, v = f.centres(x)
    g = u @ u.T
    pp = g - f.high
    pn = f.low - g
    f.project(f.n, g, len(f.cuts), f.cuts, f.d, f.p)
    hc = f.d - f.c**2

    def grad(du: Vec) -> Vec:
        dv = np.zeros_like(v)
        np.add.at(dv, f.ind, f.sig * du)
        z, w = v[:f.nz], v[f.nz:]
        dw = pull(w, rw, dv[f.nz:])
        dv[:N] += bw.T @ dw
        dz = pull(z, rz, dv[:f.nz]) @ DP
        db = dw @ z[:N].T
        db = bw * (db - (bw * db).sum(1, keepdims=True))
        return np.concatenate((dz, db)).ravel()

    vals: list[float] = []
    j: list[Vec] = []
    for sign, h in ((1., pp), (-1., pn)):
        for i, k in zip(*np.where(np.triu(h > -near, k=1)), strict=True):
            du = np.zeros_like(u)
            du[i], du[k] = sign*u[k], sign*u[i]
            vals.append(float(h[i,k]))
            j.append(grad(du))
    for a in np.flatnonzero(hc > -near):
        du = np.zeros_like(u)
        ks, p = f.cids[a], f.p[a]
        y = (p[:, None]*u[ks]).sum(0)
        np.add.at(du, ks, 2*p[:,None]*y)
        vals.append(float(hc[a]))
        j.append(grad(du))
    mat = np.vstack(j) if j else np.empty((0, x.size))
    return np.asarray(vals), mat, float(max(pp.max(), pn.max())), float(hc.max(initial=0.0))


def step(h: Vec, j: Vec, radius: float) -> Vec | None:
    n = j.shape[1]
    it = eye(n, format="csr")
    m = csr_matrix(-np.ones((n,1)))
    a = vstack((hstack((csr_matrix(j), csr_matrix((len(h),1)))), hstack((it,m)), hstack((-it,m))), format="csr")
    b = np.concatenate((-h-np.full(len(h), 2e-6), np.zeros(2*n)))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads")
        y = linprog([0.]*n+[1.], A_ub=a, b_ub=b, bounds=[(None,None)]*n+[(0,radius)], method="highs-ds",
                    options={"threads":1, "time_limit":12., "primal_feasibility_tolerance":1e-9})
    print(f"LP status {y.status}, step {y.fun}", flush=True)
    return np.asarray(y.x[:-1], dtype=np.float64) if y.success else None


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("checkpoint", type=Path)
    cli.add_argument("--masks", nargs="*", type=int)
    cli.add_argument("--steps", type=int, default=6)
    cli.add_argument("--radius", type=float, default=.02)
    cli.add_argument("--margin", type=float, default=3e-5)
    cli.add_argument("--limit", type=int, default=400000)
    args = cli.parse_args()
    masks = None if args.masks is None else set(args.masks)
    f = Fit("joint", True, TARGET-args.margin, masks)
    x: Vec = np.load(args.checkpoint)
    name = args.checkpoint.stem + "_polished"
    for k in range(args.steps+1):
        goal = f.c
        tested, gap, _ = f.separate(x, args.limit, 8192)
        if tested >= args.limit:
            return
        h, j, p, c = linearize(f, x, .0015)
        print(f"repair {k}: pair={p:.9g}, cut={max(c,gap):.9g}, constraints={len(h)}", flush=True)
        if p < .9*args.margin and max(c,gap) < .9*(TARGET**2-goal**2):
            f.save(ROOT / f"{name}.json", x)
            return
        if k == args.steps or len(h) > 20_000:
            return
        dx = step(h, j, args.radius)
        if dx is None:
            return
        x += dx
        np.save(ROOT/f"{name}.npy", x)


if __name__ == "__main__":
    main()
