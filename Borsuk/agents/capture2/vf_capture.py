"""Vertex-facet (VF) capture lemma and VF layer bound (agent capture2; statements and proofs in CAPTURE2.md).

Cell C0 = cone(w1..w4) (Gram G = (5I - J)/4), unit chord x = As, y = At in C0 ∩ B(0,R), R^2 = r = 3/10 + delta.
p = s + t, q = s - t, mu_k = min(s_k, t_k), sigma = sign(s - t).  UNBALANCED case sigma = (+,-,-,-) (all others by symmetry).
Exact reduced variables:  y = p°_1,  z = |zeta|^2 (p° = y e + zeta', e = (1,-1/3,-1/3,-1/3), zeta' = (0, zeta), sum zeta = 0),
  b = s.t,  w = sigma.mu = mu_1 - (mu_2 + mu_3 + mu_4).
Identities (CAPTURE2.md §2):  a = |p°|^2 = (4/3) y^2 + z;   c = (4/5) qbar^2 = (1/5)(pbar - y + w)^2;
  pbar^2 = 1/5 - a/4 + b + c  (=> pbar = -v/4 + (5/8) sqrt((4/5) v^2 + 16/25 - (4/5) a + (16/5) b), v = y - w);
  phi_u = <m,u> = (1/2)[-pbar^2/2 + 3 pbar y + (5/6) y^2 - (5/4) z] - p^T G (sigma ⊙ mu),  |p^T G(sigma ⊙ mu)| <= sqrt5 |m| musum;
  constraint (M1 Lemma C (*)):  a + b + c + 4|phi_u| <= 4 delta;   musum <= b / p2 (M1 step 4), |w| <= musum.
VF rigid chord (r_vf = (4 - sqrt6)/5):  s_v = rho e1, t_v = rho sqrt(2/3)(0,1,1,1), pbar_v = rho (1 + sqrt6)/4, y_v = rho (3 - sqrt6)/4,
  d_v = A(s_v - t_v) (unit), m_v = A(s_v + t_v)/2, <m_v, d_v> = 0, |m_v|^2 = s_v^2 = r_vf - 1/4.
Bounds (Delta = pbar - pbar_v, eta = y - y_v):
  |m - m_v| = (1/2) sqrt(Delta^2 + (5/3) eta^2 + (5/4) z)                                 =: tau  (exact)
  |u - d_v| <= sqrt((eta - Delta)^2/4 + (5/3)(1.5 Delta + 0.5 eta)^2 + (5/4) z) + sqrt5 musum =: Omega
  <m, d_v> = (1/2)[(y_v - pbar_v) pbar/2 + ((5/2) pbar_v + (5/6) y_v) y]                     =: L  (exact)
  eps = |L| + Omega^2/4 >= |phi_K(d*)|;  rho = tau + Omega/2 >= |m_K(d*) - m*|;  mlow = |m| - Omega/2 <= |m_K(d*)|.
Usage: python vf_capture.py sup DELTA_NUM DELTA_DEN      (rigorous sups/infs, VF union-bound term E_vf)
       python vf_capture.py empty DELTA_NUM DELTA_DEN    (certify: no unbalanced unit chord at this delta)
"""
from __future__ import annotations

import heapq
import math
import sys
from fractions import Fraction

import mpmath

from iv import I

SQ5 = I.exact(5).sqrt()
SQ6 = I.exact(6).sqrt()
RV2 = (4 - SQ6) * I.exact(1, 5)          # r_vf
RHO = RV2.sqrt()
PBV = RHO * (1 + SQ6) * I.exact(1, 4)    # pbar_v
YV = RHO * (3 - SQ6) * I.exact(1, 4)     # y_v = p°_1 at the VF chord
SV = (RV2 - I.exact(1, 4)).sqrt()        # |m_v|
DVF = RV2 - I.exact(3, 10)               # delta_vf = (5 - 2 sqrt6)/10

Box = tuple[tuple[float, float], ...]
INF = "infeasible"
UNK = "unknown"


def iabs(x: I) -> I:
    if x.lo >= 0.0:
        return x
    if x.hi <= 0.0:
        return -x
    return I(0.0, max(-x.lo, x.hi))


def quantities(box: Box, delta: I) -> dict[str, I] | str:
    y = I(*box[0])
    z = I(*box[1])
    b = I(*box[2])
    w = I(*box[3])
    v = y - w
    a = I.exact(4, 3) * y.sq() + z
    D = I.exact(4, 5) * v.sq() + I.exact(16, 25) - I.exact(4, 5) * a + I.exact(16, 5) * b
    if D.lo <= 0.0:
        return UNK
    pb = -v * I.exact(1, 4) + I.exact(5, 8) * D.sqrt()
    if pb.lo <= 0.0:
        return UNK
    c = I.exact(1, 5) * (pb - v).sq()
    abc = a + b + c
    if abc.lo > (4 * delta).hi:
        return INF
    pa = pb + y
    pbb = pb - y * I.exact(1, 3) - (I.exact(2, 3) * z).sqrt()
    pmin = I(min(pa.lo, pbb.lo), min(pa.hi, pbb.hi))
    if pmin.lo <= 0.0:
        return UNK
    p2 = pmin - 2 * b / pmin
    if p2.lo <= 0.0:
        return UNK
    mubar = b / p2                                   # >= sum mu  (upper end used)
    wabs_lo = 0.0 if w.lo <= 0.0 <= w.hi else min(abs(w.lo), abs(w.hi))
    if wabs_lo > mubar.hi:
        return INF
    mu_hi = I(0.0, mubar.hi)
    mn = (I.exact(1, 20) + abc * I.exact(1, 4)).sqrt()
    phi0 = (-(pb.sq()) * I.exact(1, 2) + 3 * pb * y + I.exact(5, 6) * y.sq() - I.exact(5, 4) * z) * I.exact(1, 2)
    phimu = SQ5 * mn * mu_hi                         # >= |p^T G (sigma ⊙ mu)|
    aphi_lo = max(0.0, (iabs(phi0) - I(phimu.hi)).lo)   # <= |phi_u| (outward-rounded subtraction)
    lhs = abc + 4 * I(aphi_lo)
    if lhs.lo > (4 * delta).hi:                      # (*) a + b + c + 4|phi_u| <= 4 delta violated on the whole box
        return INF
    Dl = pb - PBV
    et = y - YV
    om = ((et - Dl).sq() * I.exact(1, 4) + I.exact(5, 3) * (I.exact(3, 2) * Dl + I.exact(1, 2) * et).sq()
          + I.exact(5, 4) * z).sqrt() + SQ5 * mu_hi
    tau = (Dl.sq() + I.exact(5, 3) * et.sq() + I.exact(5, 4) * z).sqrt() * I.exact(1, 2)
    L = ((YV - PBV) * pb * I.exact(1, 2) + (I.exact(5, 2) * PBV + I.exact(5, 6) * YV) * y) * I.exact(1, 2)
    eps = iabs(L) + om.sq() * I.exact(1, 4)
    rho = tau + om * I.exact(1, 2)
    mlow = mn - om * I.exact(1, 2)
    return {"omega": om, "tau": tau, "eps": eps, "rho": rho, "mlow": mlow, "p2": p2, "absL": iabs(L)}


def root_box(delta: I) -> Box:
    K = (4 * delta).hi
    ymax = math.sqrt(3 * K / 4) * (1 + 1e-12)       # (4/3) y^2 <= a <= K
    return ((-ymax, ymax), (0.0, K), (0.0, K), (-1.05, 1.05))   # |w| <= sum mu <= sum p_k/2 = 2 pbar <= 1 (pbar^2 <= 1/5 + K <= 1/4)


def split(box: Box) -> tuple[Box, Box]:
    k = max(range(len(box)), key=lambda i: (box[i][1] - box[i][0]) / SCALE[i])
    lo, hi = box[k]
    mid = (lo + hi) / 2
    b1, b2 = list(box), list(box)
    b1[k] = (lo, mid)
    b2[k] = (mid, hi)
    return (tuple(b1), tuple(b2))


SCALE = [1.0, 1.0, 1.0, 1.0]


def empty(delta: I, max_boxes: int = 3_000_000) -> tuple[bool, int]:
    """DFS: True iff every box is proved infeasible (no unbalanced unit chord at this delta)."""
    stack = [root_box(delta)]
    n = 0
    while stack:
        box = stack.pop()
        n += 1
        if n > max_boxes:
            return (False, n)
        q = quantities(box, delta)
        if q == INF:
            continue
        if max(hi - lo for lo, hi in box) < 1e-13:
            return (False, n)
        stack.extend(split(box))
    return (True, n)


def sup(delta: I, key: str, sense: str, tol: float = 2e-7, max_iter: int = 40_000, rel: float = 1e-3) -> tuple[float, int, int]:
    """Rigorous sup (sense max) / inf (sense min) of key over all boxes not proved infeasible.
    Sound at any stopping point: the returned value is max(top of heap, best) and every discarded box scored <= best
    (best need not be attained). Stops at the relative gap rel or after max_iter splits."""
    sgn = 1.0 if sense == "max" else -1.0

    def score(q: dict[str, I] | str) -> float:
        if q == UNK:
            return math.inf
        assert isinstance(q, dict)
        v = q[key]
        return v.hi if sense == "max" else -v.lo

    rb = root_box(delta)
    heap: list[tuple[float, int, Box]] = [(-score(quantities(rb, delta)), 0, rb)]
    cnt, best, it = 1, -math.inf, 0
    while heap:
        ub = -heap[0][0]
        if it >= max_iter or (math.isfinite(ub) and ub - best <= max(tol, rel * abs(ub))):
            break
        _, _, box = heapq.heappop(heap)
        it += 1
        for ch in split(box):
            qc = quantities(ch, delta)
            if qc == INF:
                continue
            sc = score(qc)
            if sc <= best:
                continue
            heapq.heappush(heap, (-sc, cnt, ch))
            cnt += 1
            pt: Box = tuple(((lo + hi) / 2, (lo + hi) / 2) for lo, hi in ch)
            qp = quantities(pt, delta)
            if isinstance(qp, dict):
                vv = qp[key]
                best = max(best, vv.lo if sense == "max" else -vv.hi)   # heuristic lower value (not a certificate)
        if it % 200000 == 0:
            heap = [e for e in heap if -e[0] > best]
            heapq.heapify(heap)
        if it % 50000 == 0:
            print(f"    [{key}] it={it} ub={-heap[0][0] if heap else best:.6g} best={best:.6g} live={len(heap)}", flush=True)
    ub = max(-heap[0][0], best) if heap else best
    if not math.isfinite(ub):
        raise RuntimeError(f"no finite bound for {key}")
    return (sgn * ub, it, len(heap))


def tube_F_lower(rho0: mpmath.mpf) -> mpmath.mpf:
    r = mpmath.iv.mpf(rho0)
    s2 = mpmath.iv.sin(2 * r)
    ct = mpmath.iv.cos(r) / mpmath.iv.sin(r)
    return mpmath.mpf((r + s2 / 2 - ct * ct * (r - s2 / 2)).a)


def assemble(delta: I, n_events: int = 20) -> dict[str, float]:
    res: dict[str, float] = {}
    for key, sense in [("eps", "max"), ("rho", "max"), ("mlow", "min"), ("p2", "min"), ("omega", "max"), ("tau", "max"),
                       ("absL", "max")]:
        v, it, live = sup(delta, key, sense)
        res[key] = v
        res[key + "_it"] = it
        print(f"  {key}: {v:.9g} ({it} it)", flush=True)
    if res["p2"] <= 0:
        raise ValueError("p2 <= 0: M1 step 4 fails")
    mpmath.mp.dps = 30
    mpmath.iv.dps = 30
    epsI = mpmath.iv.mpf([res["eps"], res["eps"]])
    mlI = mpmath.iv.mpf([res["mlow"], res["mlow"]])
    if res["mlow"] <= res["eps"]:
        raise ValueError("mlow <= eps")
    gv = mpmath.mpf(mpmath.iv.sqrt(mlI * mlI - epsI * epsI).a)
    target = mpmath.mpf((mpmath.iv.mpf([gv, gv]) / (mpmath.iv.mpf(0.5) + epsI)).a)
    rho0 = mpmath.atan(target) * (1 - mpmath.mpf(10) ** -12)
    if not mpmath.iv.tan(mpmath.iv.mpf([rho0, rho0])).b <= target:
        raise ValueError("rho0 verification failed")
    Flo = tube_F_lower(rho0)
    sv = mpmath.iv.mpf([SV.lo, SV.hi])
    x = mpmath.iv.mpf([res["rho"], res["rho"]]) / sv
    if x.b >= 1:
        raise ValueError("rho >= s_v: cap lemma trivial")
    gI = (1 - mpmath.iv.sqrt(1 - x * x)) / 2
    E = 2 * n_events * epsI * gI / (mpmath.iv.mpf([gv, gv]) * mpmath.iv.mpf([Flo, Flo]))
    res.update({"g_v": float(gv), "rho0": float(rho0), "F": float(Flo), "cap": float(gI.b), "E_vf": float(E.b)})
    # review 2, fix 3: exact directed displays (exact binary endpoints -> Fraction -> floor/ceil at 6 decimals), no float rounding
    ex = {"g_v": ("lo", gv), "F": ("lo", Flo), "cap": ("hi", gI.b), "E_vf": ("hi", E.b)}
    for k in ["omega", "tau", "eps", "rho", "absL"]:
        ex[k] = ("hi", res[k])
    for k in ["mlow", "p2"]:
        ex[k] = ("lo", res[k])
    disp = {}
    for k, (side, val) in ex.items():
        fr = to_frac(val)
        n = math.floor(fr * 10**6) if side == "lo" else math.ceil(fr * 10**6)
        shown = Fraction(n, 10**6)
        assert (shown <= fr) if side == "lo" else (shown >= fr), k
        disp[k] = f"{'>=' if side == 'lo' else '<='} {n // 10**6}.{n % 10**6:06d}"
    res["display"] = disp   # type: ignore[assignment]
    return res


def to_frac(x: "mpmath.mpf | float") -> Fraction:
    """Exact rational value of a binary float or mpmath mpf."""
    if isinstance(x, float):
        return Fraction(x)
    man, exp = mpmath.mpf(x).man_exp
    return Fraction(man) * (Fraction(2) ** exp)


def main() -> None:
    mode = sys.argv[1]
    num, den = int(sys.argv[2]), int(sys.argv[3])
    delta = I.exact(num, den)
    dprime = Fraction(num, den) - Fraction(0)
    print(f"delta = {num}/{den} = {num/den:.6f}; delta_vf in [{DVF.lo:.12f}, {DVF.hi:.12f}]; d' = delta - delta_vf ~ {num/den - DVF.hi:.6f}",
          flush=True)
    if mode == "empty":
        ok, n = empty(delta)
        print(f"EMPTY={ok} boxes={n}")
    else:
        res = assemble(delta)
        dd = num / den - DVF.hi
        for k, v in res.items():
            if k != "display":
                print(f"  {k} = {v}")
        for k, v in res["display"].items():   # type: ignore[union-attr]
            print(f"  DISPLAY {k} {v}")
        if dd > 0:
            print(f"  eps/d' = {res['eps']/dd:.4f}  rho^2/d' = {res['rho']**2/dd:.4f}  E_vf/d'^2 = {res['E_vf']/dd**2:.1f}")


if __name__ == "__main__":
    main()






