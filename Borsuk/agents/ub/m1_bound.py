"""Rigorous constants for Theorem M1 (agent ub; proof in M1.md).

Variables of Lemma C: a = |p°|^2, b = s.t, c = (4/5) qbar^2, L = l^2 = |x-y|^2 in [T^2, 1].
Feasible set F(delta, T): a, b, c >= 0, L in [T^2, 1], a + b + c <= K(L) := 4 delta + (6/5)(1 - L).
  pbar^2 = L/5 - a/4 + b + c,  pmin = pbar - sqrt(3a/4)
  musum  = b / (pmin - 2b/pmin)        (>= sum_k min(s_k, t_k))
  Omega  = sqrt(5 (pbar - lam)^2 + (5/4) a) + sqrt5 musum            (bound on |u - d_sigma|)
  tau    = sqrt((pbar - lam)^2 / 4 + (5/16) a)                       (bound on |m - m0|)
  margin = (2 pbar - sqrt(3a))/4 - musum/2 - sqrt(5c/4)  must be > 0 (forces sum(sigma) = 0)
Interval branch and bound (outward rounding, iv.py): rigorous sup Omega, sup tau, inf margin, inf pmin.
Bound (Lemma K):  E_T(X) <= 15 g(rho/s0),  g(x) = (1 - sqrt(1 - x^2))/2,  s0 = sqrt(1/20),
  Delta = sqrt(1 - T^2 + omega^2);  rho_J = tau + sqrt(3/8) Delta (Jung);  rho_I = tau + Delta/2 (isodiametric on S^2).
Usage: python m1_bound.py
"""
from __future__ import annotations

import heapq
import math
import sys

from iv import I

LAM = I.exact(1, 5).sqrt()          # lambda = 1/sqrt5
S0 = I.exact(1, 20).sqrt()          # s0 = sqrt(1/20) = lambda/2
SQ5 = I.exact(5).sqrt()
SQ38 = I.exact(3, 8).sqrt()

Box = tuple[tuple[float, float], ...]
INFEASIBLE = "infeasible"
UNKNOWN = "unknown"


def quantities(box: Box, delta: I) -> dict[str, I] | str:
    a = I(*box[0])
    b = I(*box[1])
    c = I(*box[2])
    L = I(*box[3])
    K = 4 * delta + I.exact(6, 5) * (1 - L)
    slack = K - (a + b + c)
    if slack.hi < 0.0:
        return INFEASIBLE
    pb2 = L * I.exact(1, 5) - a * I.exact(1, 4) + b + c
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
    return {"omega": omega, "tau": tau, "margin": margin, "pmin": pm2, "slack": slack}


def split(box: Box) -> tuple[Box, Box]:
    k = max(range(len(box)), key=lambda i: box[i][1] - box[i][0])
    lo, hi = box[k]
    mid = (lo + hi) / 2
    b1 = list(box)
    b2 = list(box)
    b1[k] = (lo, mid)
    b2[k] = (mid, hi)
    return (tuple(b1), tuple(b2))


def bnb(delta: I, T2: I, key: str, sense: str, tol: float = 2e-6, max_iter: int = 400000) -> tuple[float, int]:
    """Rigorous sup (sense='max') or inf (sense='min') of `key` over F(delta, T). Returns (bound, iterations)."""
    Kmax = (4 * delta + I.exact(6, 5) * (1 - T2)).hi
    if Kmax < 0.0:
        return (-math.inf if sense == "max" else math.inf, 0)
    root: Box = ((0.0, Kmax), (0.0, Kmax), (0.0, Kmax), (T2.lo, 1.0))
    sgn = 1.0 if sense == "max" else -1.0

    def score(q: dict[str, I] | str) -> float:
        if q == UNKNOWN:
            return math.inf
        assert isinstance(q, dict)
        v = q[key]
        return v.hi if sense == "max" else -v.lo

    heap: list[tuple[float, int, Box]] = []
    q0 = quantities(root, delta)
    if q0 == INFEASIBLE:
        return (-math.inf if sense == "max" else math.inf, 0)
    heapq.heappush(heap, (-score(q0), 0, root))
    cnt = 1
    best = -math.inf  # best certified-feasible point value (in max orientation)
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
    ub = -heap[0][0] if heap else best
    return (sgn * ub, it)


def g(x: float) -> float:
    """Upper bound for the cap fraction (1 - sqrt(1 - x^2))/2, rounded up; 1/2 if x >= 1."""
    if x >= 1.0:
        return 0.5
    v = (1.0 - math.sqrt(1.0 - x * x)) / 2.0
    return math.nextafter(v, math.inf) * (1 + 1e-13)


def bound(delta: I, T2: I) -> dict[str, float]:
    om, n1 = bnb(delta, T2, "omega", "max")
    ta, n2 = bnb(delta, T2, "tau", "max")
    mg, n3 = bnb(delta, T2, "margin", "min")
    pm, n4 = bnb(delta, T2, "pmin", "min")
    up = 1 + 1e-12
    Delta = math.sqrt((1.0 - T2.lo) + om * om) * up
    rhoJ = (ta + SQ38.hi * Delta) * up
    rhoI = (ta + Delta / 2) * up
    s0 = S0.lo
    return {"delta": delta.hi, "T2": T2.lo, "omega": om, "tau": ta, "margin_min": mg, "pmin_min": pm,
            "E_jung": 15 * g(rhoJ / s0) * up, "E_iso": 15 * g(rhoI / s0) * up, "iters": n1 + n2 + n3 + n4}


def show(r: dict[str, float]) -> None:
    print(f"{r['delta']:.6f}  {r['T2']:.7f}  {r['omega']:.6f}  {r['tau']:.6f}  {r['margin_min']:+.5f}  "
          f"{r['pmin_min']:.5f}  {r['E_jung']:.5f}  {r['E_iso']:.5f}  ({int(r['iters'])} boxes)")
    sys.stdout.flush()


def main() -> None:
    print("delta     T^2        omega^    tau^      inf-margin inf-pmin E<=(Jung) E<=(iso)")
    for dn in (5, 10, 15, 20, 22, 24, 25, 30):
        show(bound(I.exact(dn, 10000), I.exact(1)))


if __name__ == "__main__":
    main()
