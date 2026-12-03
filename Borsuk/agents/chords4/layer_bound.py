"""Rigorous constants for the layer bound (agent chords4; proof in LAYER.md). Extends ub's m1_bound.py (M1.md, Lemma C).

Lemma C variables (T = 1, chord length l = 1): a = |p°|^2, b = s.t, c = (4/5) qbar^2, feasible a, b, c >= 0,
a + b + c + 4|phi_u| <= K = 4 delta (phi_u = <m, u> of the captured chord).
  pbar = sqrt(1/5 - a/4 + b + c), pmin = pbar - sqrt(3a/4), musum = b / (pmin - 2b/pmin)   (M1 steps 3-4)
  Omega = sqrt(5 (pbar - lam)^2 + 5a/4) + sqrt5 musum      >= |u - d_sigma|      (M1 step 6)
  tau   = sqrt((pbar - lam)^2/4 + 5a/16)                   >= |m - m0|           (M1 step 7)
  margin = (2 pbar - sqrt(3a))/4 - musum/2 - sqrt(5c/4) > 0  forces sum(sigma) = 0 (M1 step 5)
New (LAYER.md, Lemma D):
  |sigma.p°| <= (4/(3 pbar)) [ (K - a - b - c)/4 + (5/8) a + (pbar/4 + (5/4) sqrt(3a/4)) musum ]
  eps  = Omega^2/4 + (5 lam/8) |sigma.p°|            >= |phi_K(d*)|        (layer half-width at the rigid direction)
  rho1 = tau + Omega/2                                >= |m_K(d*) - m*|     (cap radius)
  mlow = sqrt(1/20 + (a + b + c)/4) - Omega/2         <= |m_K(d*)|
Final bound (LAYER.md, Theorem L):  E_1(X) <= 30 eps g(rho1/s0) / (g1 F(rho0)),
  g1 = sqrt(mlow^2 - eps^2),  tan(rho0) <= g1/(1/2 + eps),  F(r) = r + sin(2r)/2 - cot(r)^2 (r - sin(2r)/2),
  g(x) = (1 - sqrt(1 - x^2))/2.
Usage: uv run --no-project --with mpmath python layer_bound.py [delta_num delta_den ...]
"""
from __future__ import annotations

import heapq
import math
import sys

import mpmath

from iv import I

LAM = I.exact(1, 5).sqrt()          # lambda = 1/sqrt5
S0 = I.exact(1, 20).sqrt()          # s0 = sqrt(1/20)
SQ5 = I.exact(5).sqrt()

Box = tuple[tuple[float, float], ...]
INFEASIBLE = "infeasible"
UNKNOWN = "unknown"


def quantities(box: Box, delta: I) -> dict[str, I] | str:
    a = I(*box[0])
    b = I(*box[1])
    c = I(*box[2])
    K = 4 * delta
    slack = K - (a + b + c)
    if slack.hi < 0.0:
        return INFEASIBLE
    pb2 = I.exact(1, 5) - a * I.exact(1, 4) + b + c
    if pb2.lo <= 0.0:
        return UNKNOWN
    pb = pb2.sqrt()
    pmin = pb - (a * I.exact(3, 4)).sqrt()
    if pmin.lo <= 0.0:
        return UNKNOWN
    pm2 = pmin - 2 * b / pmin
    if pm2.lo <= 0.0:
        return UNKNOWN
    musum = b / pm2
    d = pb - LAM
    omega = (5 * d.sq() + I.exact(5, 4) * a).sqrt() + SQ5 * musum
    tau = (d.sq() * I.exact(1, 4) + I.exact(5, 16) * a).sqrt()
    margin = (2 * pb - (3 * a).sqrt()) * I.exact(1, 4) - musum * I.exact(1, 2) - (I.exact(5, 4) * c).sqrt()
    phimax = I(max(slack.lo, 0.0), slack.hi) * I.exact(1, 4)
    pomax = (a * I.exact(3, 4)).sqrt()      # max_k |p°_k| for a zero-sum vector with |p°|^2 = a
    spp = (4 / (3 * pb)) * (phimax + I.exact(5, 8) * a + (pb * I.exact(1, 4) + I.exact(5, 4) * pomax) * musum)
    eps = omega.sq() * I.exact(1, 4) + (I.exact(5, 8) * LAM) * spp
    rho1 = tau + omega * I.exact(1, 2)
    mnorm = (I.exact(1, 20) + (a + b + c) * I.exact(1, 4)).sqrt()
    mlow = mnorm - omega * I.exact(1, 2)
    return {"omega": omega, "tau": tau, "margin": margin, "pmin": pm2, "slack": slack,
            "eps": eps, "rho1": rho1, "mlow": mlow}


def split(box: Box) -> tuple[Box, Box]:
    k = max(range(len(box)), key=lambda i: box[i][1] - box[i][0])
    lo, hi = box[k]
    mid = (lo + hi) / 2
    b1 = list(box)
    b2 = list(box)
    b1[k] = (lo, mid)
    b2[k] = (mid, hi)
    return (tuple(b1), tuple(b2))


def bnb(delta: I, key: str, sense: str, tol: float = 1e-7, max_iter: int = 2000000) -> tuple[float, int]:
    """Rigorous sup (sense='max') or inf (sense='min') of `key` over the feasible set. Returns (bound, iterations)."""
    Kmax = (4 * delta).hi
    root: Box = ((0.0, Kmax), (0.0, Kmax), (0.0, Kmax))
    sgn = 1.0 if sense == "max" else -1.0

    def score(q: dict[str, I] | str) -> float:
        if q == UNKNOWN:
            return math.inf
        assert isinstance(q, dict)
        v = q[key]
        return v.hi if sense == "max" else -v.lo

    heap: list[tuple[float, int, Box]] = []
    q0 = quantities(root, delta)
    heapq.heappush(heap, (-score(q0), 0, root))
    cnt = 1
    best = -math.inf
    it = 0
    while heap:
        negub, _, box = heap[0]
        ub = -negub
        if ub - best <= tol or it >= max_iter:
            break
        heapq.heappop(heap)
        it += 1
        for child in split(box):
            qc = quantities(child, delta)
            if qc == INFEASIBLE:
                continue
            heapq.heappush(heap, (-score(qc), cnt, child))
            cnt += 1
            pt: Box = tuple(((lo + hi) / 2, (lo + hi) / 2) for lo, hi in child)
            qp = quantities(pt, delta)
            if isinstance(qp, dict) and qp["slack"].lo >= 0.0:
                v = qp[key]
                best = max(best, v.lo if sense == "max" else -v.hi)
    if it >= max_iter:
        raise RuntimeError(f"bnb did not converge for {key}")
    ub = -heap[0][0] if heap else best
    return (sgn * ub, it)


def tube_F_lower(rho0: mpmath.mpf) -> mpmath.mpf:
    """Rigorous lower bound of F(rho0) = rho0 + sin(2 rho0)/2 - cot(rho0)^2 (rho0 - sin(2 rho0)/2) (mpmath interval)."""
    r = mpmath.iv.mpf(rho0)
    s2 = mpmath.iv.sin(2 * r)
    ct = mpmath.iv.cos(r) / mpmath.iv.sin(r)
    F = r + s2 / 2 - ct * ct * (r - s2 / 2)
    return mpmath.mpf(F.a)


def final_bound(delta: I, verbose: bool = True) -> dict[str, float]:
    eps, n1 = bnb(delta, "eps", "max")
    rho1, n2 = bnb(delta, "rho1", "max")
    mlow, n3 = bnb(delta, "mlow", "min")
    mg, n4 = bnb(delta, "margin", "min")
    pm, n5 = bnb(delta, "pmin", "min")
    om, n6 = bnb(delta, "omega", "max")
    if mg <= 0.0 or pm <= 0.0:
        raise ValueError(f"Lemma C hypotheses fail: margin {mg}, pmin {pm}")
    mpmath.mp.dps = 30
    mpmath.iv.dps = 30
    epsI = mpmath.iv.mpf([eps, eps])
    mlI = mpmath.iv.mpf([mlow, mlow])
    if mlow <= eps:
        raise ValueError("mlow <= eps")
    g1I = mpmath.iv.sqrt(mlI * mlI - epsI * epsI)
    g1 = mpmath.mpf(g1I.a)                                    # rigorous lower bound for |grad phi(d*)|
    ratio = mpmath.iv.mpf([g1, g1]) / (mpmath.iv.mpf(0.5) + epsI)
    target = mpmath.mpf(ratio.a)                               # tan(rho0) must be <= target
    rho0 = mpmath.atan(target) * (1 - mpmath.mpf(10) ** -12)  # candidate, then verify tan(rho0) <= target rigorously
    tanI = mpmath.iv.tan(mpmath.iv.mpf([rho0, rho0]))
    if not tanI.b <= target:
        raise ValueError("rho0 verification failed")
    Flo = tube_F_lower(rho0)
    x = mpmath.iv.mpf([rho1, rho1]) / mpmath.iv.sqrt(mpmath.iv.mpf(1) / 20)
    if x.b >= 1:
        raise ValueError("rho1 >= s0: cap lemma trivial")
    gI = (1 - mpmath.iv.sqrt(1 - x * x)) / 2
    E = 30 * epsI * gI / (mpmath.iv.mpf([g1, g1]) * mpmath.iv.mpf([Flo, Flo]))
    res = {"delta": delta.hi, "eps": eps, "eps/delta": eps / delta.lo, "rho1": rho1, "mlow": mlow, "omega": om,
           "margin": mg, "pmin": pm, "g1": float(g1), "rho0": float(rho0), "F": float(Flo),
           "area_bound": float(2 * mpmath.pi ** 2 / Flo), "cap": float(gI.b), "E_upper": float(E.b),
           "E_over_delta2": float(E.b) / delta.lo ** 2, "boxes": n1 + n2 + n3 + n4 + n5 + n6}
    if verbose:
        print("  ".join(f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}" for k, v in res.items()))
        sys.stdout.flush()
    return res


def main() -> None:
    args = sys.argv[1:]
    if args:
        pairs = [(int(args[i]), int(args[i + 1])) for i in range(0, len(args), 2)]
    else:
        pairs = [(2, 1000), (3, 1000), (4, 1000), (42, 10000), (44, 10000), (45, 10000)]
    for num, den in pairs:
        final_bound(I.exact(num, den))


if __name__ == "__main__":
    main()
