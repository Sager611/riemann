"""Fit the 24 designated lengths to 1 before exact midpoint normalization."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import monotonic
from typing import TypedDict

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
R, G, W, N = .322, .300, 120.04, 48
S = .45*np.pi/180
PAD = 4e-7
CAP = (1-PAD)**2
O = np.arange(0, N, 2)
E = O+1
I, J = np.triu_indices(N, 1)
keep = (I % 2 != 0) | (J != I+1)
I, J = I[keep], J[keep]
C = 1-.5/R
T = np.sqrt(1-C*C)
P = np.sqrt(R)*np.array([[1., 0.], [C, T], [2*C*C-1, 2*C*T]])
# Linear angular constraints on the scaled lifts, with a dummy zero angle.
pos = np.r_[E[0], O[:-1], E[1:], O, E, N]
neg = np.r_[N, O[1:], O[:-1], E, O, O[-1]]
rhs = S*np.r_[W, np.zeros(len(O)-1), np.full(len(O)-1, W),
              np.zeros(len(O)), np.full(len(O), W), -240.]


class Seed(TypedDict):
    sites: list[list[float]]


class Expired(Exception):
    pass


def cart(q: A) -> tuple[A, A]:
    t = q[:, 3]/.45
    u = np.column_stack((np.cos(t), np.sin(t)))
    return np.column_stack((q[:, :2], q[:, 2:3]*u)), u


def sq(d: A) -> A:
    return np.einsum("ij,ij->i", d, d)


def polar_gradient(gr: A, x: A, u: A) -> A:
    return np.column_stack((gr[:, :2], np.einsum("ij,ij->i", gr[:, 2:], u),
                            (gr[:, 3]*x[:, 2]-gr[:, 2]*x[:, 3])/.45))


def residuals(q: A, x: A) -> tuple[A, A, A, A, A]:
    d = x[I]-x[J]
    norm = sq(x)
    a = np.r_[q[:, 3], 0.]
    return (sq(d)-CAP, norm-R+PAD, norm[:, None]+R-2*x[:, :2]@P.T-CAP,
            (a[pos]-a[neg]-rhs+PAD*S), G+PAD-q[:, 2])


def loss(z: A, angle_weight: float, deadline: float) -> tuple[float, A]:
    if monotonic() >= deadline:
        raise Expired
    q = z.reshape(N, 4)
    x, u = cart(q)
    d, pair = x[I]-x[J], x[O]-x[E]
    eq = sq(pair)-1.
    cross, norm, ct, ang, gate = (np.maximum(v, 0.) for v in residuals(q, x))
    g = x*(norm+ct.sum(axis=1))[:, None]
    g[:, :2] -= ct@P
    nz = cross > 0.
    i, j = I[nz], J[nz]
    move = cross[nz, None]*d[nz]
    for k in range(4):
        g[:, k] += (np.bincount(i, move[:, k], minlength=N)
                    -np.bincount(j, move[:, k], minlength=N))
    g[O] += eq[:, None]*pair
    g[E] -= eq[:, None]*pair
    pg = polar_gradient(g, x, u)
    pg[:, 2] -= gate
    pg[:, 3] += angle_weight*(np.bincount(pos, ang, minlength=N+1)
                              -np.bincount(neg, ang, minlength=N+1))[:N]
    return (float((eq@eq+cross@cross+norm@norm+np.sum(ct*ct))/4
                  +(angle_weight*(ang@ang)+gate@gate)/2), pg.ravel())


def polish(q: A) -> A:
    """Minimum first-order corrections for the disjoint pair equalities."""
    q = q.copy()
    for _ in range(3):
        x, u = cart(q)
        d = x[O]-x[E]
        g = polar_gradient(np.column_stack((d, -d)).reshape(N, 4), x, u)
        change = (sq(d)-1)/(2*(sq(g[O])+sq(g[E])))
        q -= np.repeat(change, 2)[:, None]*g
    return q


def try_fit(seed: A, seconds: float) -> None:
    rng = np.random.default_rng(5156)
    deadline = monotonic()+seconds
    best, carry = float("inf"), seed
    for attempt in range(9):  # seed plus at most eight restarts
        start = carry.copy() if attempt % 2 else seed.copy()
        if attempt:
            start += rng.normal(0., 10**(-6+((attempt-1)//2)), start.shape)
        z = start.ravel()
        for aw in (1., 4.):
            res = minimize(loss, z, args=(aw, deadline), jac=True, method="L-BFGS-B",
                           options={"maxiter": 3000, "maxcor": 30, "ftol": 1e-27, "gtol": 1e-14})
            z = res.x
            if res.fun < best:
                best, carry = float(res.fun), z.reshape(N, 4)
            q = polish(z.reshape(N, 4))
            x, _ = cart(q)
            err = float(np.max(np.abs(sq(x[O]-x[E])-1.)))
            cross, norm, ct, ang, gate = residuals(q, x)
            slack = (float(1-np.sqrt(CAP+max(cross.max(), ct.max()))),
                     float(PAD-norm.max()), float(PAD-gate.max()),
                     float(PAD-ang.max()/S))
            print(f"{attempt=} {aw=} iterations={res.nit} {err=:.3g} {slack=}", flush=True)
            if err < 2e-13 and min(slack) > 1.5e-7:
                q[:, 3] /= S
                row = {"r": R, "g": G, "width": W, "sites": q.tolist()}
                (ROOT/"witness.json").write_text(json.dumps(row, indent=1)+"\n")
                return
    raise SystemExit("No fit with the required slack in nine starts")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seconds", type=float, default=180.)
    opt = cli.parse_args()
    row: Seed = json.loads((ROOT.parent/"arcrcover"/"witness.json").read_text())
    seed = np.asarray(row["sites"], dtype=np.float64)
    seed[:, 3] *= S
    try:
        try_fit(seed, opt.seconds)
    except Expired:
        raise SystemExit("Fit time limit exceeded") from None
