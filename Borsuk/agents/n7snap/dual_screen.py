"""Numerical screen of a 3-parameter uniform SNAP+ dual relaxation."""

import numpy as np
from numpy.typing import NDArray
from itertools import product

Arr = NDArray[np.float64]
L = 0.92
H = 1-L


def inputs() -> tuple[Arr, Arr, Arr]:
    r, alpha, beta = (a.ravel() for a in np.meshgrid(
        np.linspace(0.317, 0.375, 31), np.linspace(0.175, 1/3, 51), np.linspace(0.2, 1, 81), indexing="ij"))
    d = alpha*np.sqrt(r)
    s = r-d*d
    t = beta*np.sqrt(r)
    v = np.sqrt(np.maximum(0, r-t*t))
    rr = np.sqrt(s)
    delta = rr-L*np.sqrt(r)
    fixed = d-delta <= H*(d+np.sqrt(1-s))
    angular = np.arccos(np.minimum(1, 1/(2*rr)))
    # angular = half the supplement of the maximum triangle gap.
    h2 = s/4 - (t+d)*d*d/np.maximum(t-d, 1e-9)
    hmax = np.minimum(1/(2*rr)-rr, rr/2+np.sqrt(np.maximum(0, h2)))
    a_edge = 0.5-r-d*t
    b_near = (t+d)*(hmax*hmax-d*d)/(2*hmax*d)-hmax
    # Necessary: vertex support and edge-normal support both bound v.
    eps = 1e-12
    ok = ((s <= 1/3+eps) & (h2>=-eps) & ~fixed
          & (beta >= (alpha*2*r/(1-2*r))-eps)
          & (beta >= (3*alpha**2/(1-2*alpha))-eps)
          & (a_edge >= np.sin(angular)*rr*v-eps)
          & (b_near >= np.sin(angular)*v-eps)
          & (v*v*(2*d*a_edge+(t+d)*d*d) <= (t-d)*a_edge*a_edge+eps)
          & (2*d*hmax**2*v*v <= a_edge*((t-d)*hmax**2-(t+d)*d*d)+eps))
    return r[ok], d[ok], t[ok]


def bounds(r: Arr, d: Arr, t: Arr) -> tuple[Arr, Arr]:
    s = r-d*d
    v2 = np.maximum(0, r-t*t)
    cap = np.sqrt(s)-L*np.sqrt(r)
    best = np.full_like(r, np.inf)
    bestm = np.zeros((len(r), 3))
    for a, b, k in product(np.linspace(.68, .99, 32), np.linspace(.01, .33, 33), (0, .04, .08, .12, .16, .20, .24, .28, .32, .36)):
        af = a+b+k
        n = af-L*L
        if n < .025:
            continue
        kap = (a-L)*b/(H*a+b+k)
        cap2 = cap**2-kap**2*v2
        q = np.minimum(np.sqrt(np.maximum(0, cap2)), np.maximum(0, L*(a*d-b*t)/af))
        ans = (s+kap*kap*v2+q*q+k*r+(a+b)*(1-r)
               + ((a-L)**2*s+(b+L*kap)**2*v2+(-a*d+b*t+L*q)**2)/n)
        ok = (cap2 >= 0) & (ans < best)
        best[ok] = ans[ok]
        bestm[ok] = (a, b, k)
    return best, bestm


def main() -> None:
    r, d, t = inputs()
    bd, m = bounds(r, d, t)
    ind = np.argsort(bd)[-6:]
    print(f"numerical scalar screen {len(r)} points, failures {np.sum(bd>1)}")
    for i in ind:
        print(f"r={r[i]:.7f} d={d[i]:.7f} t={t[i]:.7f} bound={bd[i]:.7f} a,b,k={m[i]}")
    r, d, t = np.array([.34, .375]), np.array([.19152594768226375, np.sqrt(.375)/3]), np.array([.5745778430467912, np.sqrt(.375)])
    print("disphenoid, regular top:", bounds(r, d, t))


if __name__ == "__main__":
    main()
