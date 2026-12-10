"""One degree-two relaxation of a tied-hub triangle; feasible is not a lift."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from probe import C, CONTACTS, H, LENDERS, N


type Array = NDArray[np.float64]
NVAR = 18
PAIRS = tuple(combinations_with_replacement(range(NVAR), 2))
MAP = {p: 1 + NVAR + i for i, p in enumerate(PAIRS)}
DIM = 1 + NVAR + len(PAIRS)
CAP = 5 / 8


def linear(coeff: Array, const: float = 0) -> Array:
    value = np.zeros(DIM)
    value[0] = const
    value[1 : NVAR + 1] = coeff
    return value


def product(a: Array, b: Array) -> Array:
    out = linear(a[0] * b[1 : NVAR + 1] + b[0] * a[1 : NVAR + 1], a[0] * b[0])
    for i, j in PAIRS:
        out[MAP[i, j]] = a[i + 1] * b[j + 1]
        if i != j:
            out[MAP[i, j]] += a[j + 1] * b[i + 1]
    return out


def ball(i: int, c: Array, r2: float) -> Array:
    out = linear(np.zeros(NVAR), r2 - float(np.dot(c, c)))
    for j in range(6):
        k = 6 * i + j
        out[k + 1] = 2 * c[j]
        out[MAP[k, k]] = -1
    return out


def unit_edge(i: int, j: int) -> Array:
    out = linear(np.zeros(NVAR), -1)
    for k in range(6):
        u, v = 6 * i + k, 6 * j + k
        out[MAP[u, u]] = 1
        out[MAP[v, v]] = 1
        out[MAP[u, v]] = -2
    return out


def axis_samples() -> tuple[Array, ...]:
    # Rational samples of one circle and their opposite sites, e.g. quaternion
    # (m,H0) rotations of (7,-7,0)/20. The irrational centres used below are
    # inflated heuristically only; no dual witness is taken on trust.
    base = np.array([7.,-7.,0.]) / 20
    v = H[0]
    pts = []
    for m in (0., 1., 2., 3., 5., 9., 16.):
        u = ((m*m-3)*base + 2*m*np.cross(v,base))/(m*m+3)
        for sign in (1.,-1.):
            for shift in (0,1,2):
                b = np.roll(u,shift)*sign
                pts.append(C+np.r_[b/7,b])
    return tuple(pts)


def solve(owner: int, other: int) -> None:
    lins = []
    extra = []
    eyes = np.eye(NVAR)
    for d in eyes:
        lins.extend((linear(d,CAP),linear(-d,CAP)))
    for i,(cone, winners) in enumerate(((1,(owner,)),(1,(other,)),(0,tuple({owner,other})))):
        for j in range(4):
            if j != cone:
                lins.append(linear((H[j]-H[cone]) @ eyes[6*i+3:6*i+6]))
        for a in winners:
            for j in range(4):
                if j != a:
                    lins.append(linear((H[a]-H[j]) @ eyes[6*i:6*i+3]))
        extra.append(ball(i,np.zeros(6),.365 if i==2 and owner!=other else .375))
        extra.append(-ball(i,np.zeros(6),.262))
        for c in (*CONTACTS,*LENDERS,*axis_samples()):
            extra.append(ball(i,c,1.000001))
        q = N @ eyes[6*i+3:6*i+6]
        if i<2:
            lins.append(linear(q, .433013))
        else:
            lins.append(linear(-q))
    for i,j in ((0,1),(0,2),(1,2)):
        poly = unit_edge(i,j)
        extra.extend((poly,-poly))
    prod = [product(l,r) for l,r in combinations_with_replacement(lins,2)]
    polys = np.stack((*lins,*extra,*prod))
    # Covariance PSD gives these valid quadratic inequalities; use selected
    # rational squares rather than represent a PSD matrix in a linear solver.
    bounds = [(-CAP,CAP)]*NVAR+[(0. if i==j else -CAP**2,CAP**2) for i,j in PAIRS]
    fit = linprog(np.zeros(DIM-1),A_ub=csr_matrix(-polys[:,1:]),b_ub=polys[:,0],bounds=bounds,method="highs",options={"time_limit":18.0})
    print(f"owners={owner},{other} rows={len(polys)} status={fit.status} {fit.message}",flush=True)
    if fit.success:
        mean = fit.x[:NVAR]
        moments = np.zeros((NVAR,NVAR))
        for i,j in PAIRS:
            moments[i,j]=moments[j,i]=fit.x[MAP[i,j]-1]
        evals = np.linalg.eigvalsh(moments-np.outer(mean,mean))
        print("moment rank diagnostic", float(evals[0]), float(evals[-1]), flush=True)


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("owner",type=int,choices=range(4))
    p.add_argument("other",type=int,choices=range(4))
    args=p.parse_args()
    solve(args.owner,args.other)
