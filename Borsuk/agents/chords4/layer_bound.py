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
    """box = (a, b, c) [T = 1, L = 1] or (a, b, c, L) with L = |x - y|^2 in [T^2, 1] (E_T version, LAYER.md §10)."""
    a = I(*box[0])
    b = I(*box[1])
    c = I(*box[2])
    L = I(*box[3]) if len(box) > 3 else I(1.0)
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
    phimax = I(max(slack.lo, 0.0), slack.hi) * I.exact(1, 4)
    pomax = (a * I.exact(3, 4)).sqrt()      # max_k |p°_k| for a zero-sum vector with |p°|^2 = a
    spp = (4 / (3 * pb)) * (phimax + I.exact(5, 8) * a + (pb * I.exact(1, 4) + I.exact(5, 4) * pomax) * musum)
    oneL = I(max((1 - L).lo, 0.0), max((1 - L).hi, 0.0))
    eps = omega.sq() * I.exact(1, 4) + oneL * I.exact(1, 4) + (I.exact(5, 8) * LAM) * spp
    lemM = (oneL * I.exact(1, 2) + omega.sq() * I.exact(1, 4)).sqrt()   # >= |m_K(d*) - m| (Lemma M, one chord of length 1)
    rho1 = tau + lemM
    mnorm = (L * I.exact(1, 20) + (a + b + c) * I.exact(1, 4)).sqrt()
    mlow = mnorm - lemM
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


def bnb(delta: I, key: str, sense: str, T2: I | None = None, tol: float = 1e-7, max_iter: int = 4000000) -> tuple[float, int]:
    """Rigorous sup (sense='max') or inf (sense='min') of `key` over the feasible set. Returns (bound, iterations).
    T2 None: chords of length 1 (E_1); else chords of length in [T, 1] (E_T), L = length^2 a fourth variable."""
    if T2 is None:
        Kmax = (4 * delta).hi
        root: Box = ((0.0, Kmax), (0.0, Kmax), (0.0, Kmax))
    else:
        Kmax = (4 * delta + I.exact(6, 5) * (1 - T2)).hi
        root = ((0.0, Kmax), (0.0, Kmax), (0.0, Kmax), (T2.lo, 1.0))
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
            sc = score(qc)
            if sc <= best:
                continue            # cannot raise the bound above the certified-feasible value best (<= true sup)
            heapq.heappush(heap, (-sc, cnt, child))
            cnt += 1
            pt: Box = tuple(((lo + hi) / 2, (lo + hi) / 2) for lo, hi in child)
            qp = quantities(pt, delta)
            if isinstance(qp, dict) and qp["slack"].lo >= 0.0:
                v = qp[key]
                best = max(best, v.lo if sense == "max" else -v.hi)
        if it % 100000 == 0:        # memory: drop boxes dominated by best (sound: the returned bound is max(top, best))
            heap = [e for e in heap if -e[0] > best]
            heapq.heapify(heap)
    if it >= max_iter:
        raise RuntimeError(f"bnb did not converge for {key}")
    ub = max(-heap[0][0], best) if heap else best
    return (sgn * ub, it)


def tube_F_lower(rho0: mpmath.mpf) -> mpmath.mpf:
    """Rigorous lower bound of F(rho0) = rho0 + sin(2 rho0)/2 - cot(rho0)^2 (rho0 - sin(2 rho0)/2) (mpmath interval)."""
    r = mpmath.iv.mpf(rho0)
    s2 = mpmath.iv.sin(2 * r)
    ct = mpmath.iv.cos(r) / mpmath.iv.sin(r)
    F = r + s2 / 2 - ct * ct * (r - s2 / 2)
    return mpmath.mpf(F.a)


def final_bound(delta: I, verbose: bool = True, T2: I | None = None, claim: tuple[int, int] | None = None) -> dict[str, float]:
    if T2 is None:
        eps, n1 = bnb(delta, "eps", "max", T2, 1e-7)
        rho1, n2 = bnb(delta, "rho1", "max", T2, 1e-7)
        mlow, n3 = bnb(delta, "mlow", "min", T2, 1e-7)
        mg, n4 = bnb(delta, "margin", "min", T2, 1e-7)
        pm, n5 = bnb(delta, "pmin", "min", T2, 1e-7)
        om, n6 = bnb(delta, "omega", "max", T2, 1e-7)
    else:
        Kmax = (4 * delta + I.exact(6, 5) * (1 - T2)).hi
        root4: Box = ((0.0, Kmax), (0.0, Kmax), (0.0, Kmax), (T2.lo, 1.0))
        qf = lambda b: quantities(b, delta)  # noqa: E731
        eps, n1 = certify(qf, root4, "eps", "max")
        rho1, n2 = certify(qf, root4, "rho1", "max")
        mlow, n3 = certify(qf, root4, "mlow", "min")
        mg, n4 = certify(qf, root4, "margin", "min", 0.05)
        pm, n5 = certify(qf, root4, "pmin", "min", 0.05)
        om, n6 = certify(qf, root4, "omega", "max")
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
    res = {"delta": delta.hi, "T2": (T2.lo if T2 is not None else 1.0), "eps": eps, "eps/delta": eps / delta.lo, "rho1": rho1, "mlow": mlow, "omega": om,
           "margin": mg, "pmin": pm, "g1": float(g1), "rho0": float(rho0), "F": float(Flo),
           "area_bound": float(2 * mpmath.pi ** 2 / Flo), "cap": float(gI.b), "E_upper": float(E.b),
           "E_over_delta2": float(E.b) / delta.lo ** 2, "boxes": n1 + n2 + n3 + n4 + n5 + n6}
    # reviewer fix (2026-12-03): directed display — upper bounds rounded up, lower bounds rounded down; the claim E_1 < 1 is
    # decided by comparing the interval upper end E.b with an exact rational threshold, not by a printed float.
    thr = mpmath.iv.mpf(1)
    res["E_lt_1"] = bool(E.b < thr.a)
    if claim is not None:                     # reviewer fix (2nd review, C): assert the printed decimal as an interval comparison
        num, den = claim
        assert E.b <= (mpmath.iv.mpf(num) / den).a, f"claim E <= {num}/{den} fails"
        res["claim_ok"] = f"E <= {num}/{den} asserted"
    if verbose:
        up = {"eps", "rho1", "omega", "cap", "E_upper", "area_bound"}
        dn = {"mlow", "margin", "pmin", "g1", "F"}
        out = []
        for k, v in res.items():
            if isinstance(v, float) and k in up:
                out.append(f"{k}<={_up(v, 6)}")
            elif isinstance(v, float) and k in dn:
                out.append(f"{k}>={_dn(v, 6)}")
            elif isinstance(v, float):
                out.append(f"{k}={v:.6g}")
            else:
                out.append(f"{k}={v}")
        print("  ".join(out))
        sys.stdout.flush()
    return res


def _up(x: float, nd: int) -> str:
    """Decimal display rounded up (for upper bounds)."""
    return f"{math.ceil(x * 10 ** nd) / 10 ** nd:.{nd}f}"


def _dn(x: float, nd: int) -> str:
    """Decimal display rounded down (for lower bounds)."""
    return f"{math.floor(x * 10 ** nd) / 10 ** nd:.{nd}f}"


# ---------------------------------------------------------------------------------------------------------------------------
# Memory-light certification for the 4-variable runs: depth-first verification that a quantity is <= (or >=) a target on every
# feasible box (boxes are split until their interval enclosure decides the comparison). Targets come from sampling + a margin.

def dfs_verify(qfun, root: Box, key: str, sense: str, target: float, min_width: float = 1e-9,
               max_boxes: int = 50000000) -> tuple[bool, int, float]:
    """True iff every box of the root is decided against target. On failure returns the value found in the tiny undecided box
    (used only to raise the next target; rigour comes from a successful run)."""
    stack = [root]
    n = 0
    while stack:
        box = stack.pop()
        n += 1
        if n > max_boxes:
            return (False, n, target)
        q = qfun(box)
        if q == INFEASIBLE:
            continue
        if isinstance(q, dict):
            v = q[key]
            if (sense == "max" and v.hi <= target) or (sense == "min" and v.lo >= target):
                continue
            if max(hi - lo for lo, hi in box) < min_width:
                return (False, n, v.hi if sense == "max" else v.lo)
        elif max(hi - lo for lo, hi in box) < min_width:
            return (False, n, target)
        stack.extend(split(box))
    return (True, n, target)


def sample_extreme(qfun, root: Box, key: str, sense: str, n: int = 20000, seed: int = 7) -> float:
    import random
    rnd = random.Random(seed)
    best = -math.inf if sense == "max" else math.inf
    for _ in range(n):
        pt = tuple((v, v) for v in (lo + (hi - lo) * rnd.random() ** (0.3 if k < 3 else 1.0) for k, (lo, hi) in enumerate(root)))
        q = qfun(pt)
        if isinstance(q, dict) and q["slack"].lo >= 0.0:
            v = q[key]
            best = max(best, v.hi) if sense == "max" else min(best, v.lo)
    return best


def certify(qfun, root: Box, key: str, sense: str, rel: float = 1e-3) -> tuple[float, int]:
    """Rigorous bound: returns target with key <= target (max) / >= target (min) on the whole feasible set (successful DFS)."""
    est = sample_extreme(qfun, root, key, sense)
    ntot = 0
    for _ in range(60):
        target = est + abs(est) * rel if sense == "max" else est - abs(est) * rel
        ok, n, found = dfs_verify(qfun, root, key, sense, target)
        ntot += n
        if ok:
            return (target, ntot)
        if (sense == "max" and found > est) or (sense == "min" and found < est):
            est = found                      # an undecided tiny box reached beyond the estimate: move the estimate there
        else:
            rel *= 2
    raise RuntimeError(f"certify failed for {key}")


# ---------------------------------------------------------------------------------------------------------------------------
# delta^2 law on (0, delta_max] (LAYER.md Corollary L2): scaled variables a = delta a', b = delta b', c = delta c' (a'+b'+c' <= 4),
# delta itself an interval variable in [0, delta_max]; every quantity below is written without division by delta.
#   eps/delta = Omega'^2/4 + (5 lam/8) spp/delta,  rho1^2/delta = (tau' + Omega'/2)^2,  Omega = sqrt(delta) Omega', tau = sqrt(delta) tau'.

def quantities_scaled(box: Box) -> dict[str, I] | str:
    a1 = I(*box[0])
    b1 = I(*box[1])
    c1 = I(*box[2])
    dl = I(*box[3])
    slack1 = 4 - (a1 + b1 + c1)
    if slack1.hi < 0.0:
        return INFEASIBLE
    pb2 = I.exact(1, 5) + dl * (b1 + c1 - a1 * I.exact(1, 4))
    if pb2.lo <= 0.0:
        return UNKNOWN
    pb = pb2.sqrt()
    sd = dl.sqrt()
    pmin = pb - sd * (a1 * I.exact(3, 4)).sqrt()
    if pmin.lo <= 0.0:
        return UNKNOWN
    pm2 = pmin - 2 * dl * b1 / pmin
    if pm2.lo <= 0.0:
        return UNKNOWN
    d1 = (b1 + c1 - a1 * I.exact(1, 4)) / (pb + LAM)                  # (pbar - lam)/delta
    om1 = (5 * dl * d1.sq() + I.exact(5, 4) * a1).sqrt() + SQ5 * sd * b1 / pm2
    ta1 = (dl * d1.sq() * I.exact(1, 4) + I.exact(5, 16) * a1).sqrt()
    phim1 = I(max(slack1.lo, 0.0), slack1.hi) * I.exact(1, 4)
    pomax_over_sd = (a1 * I.exact(3, 4)).sqrt()                        # max|p°_k| / sqrt(delta)
    spp1 = (4 / (3 * pb)) * (phim1 + I.exact(5, 8) * a1 + (pb * I.exact(1, 4) + I.exact(5, 4) * sd * pomax_over_sd) * b1 / pm2)
    eps1 = om1.sq() * I.exact(1, 4) + (I.exact(5, 8) * LAM) * spp1     # eps / delta
    r1 = (ta1 + om1 * I.exact(1, 2)).sq()                              # rho1^2 / delta
    margin = (2 * pb - sd * (3 * a1).sqrt()) * I.exact(1, 4) - dl * b1 / (2 * pm2) - sd * (I.exact(5, 4) * c1).sqrt()
    return {"eps1": eps1, "r1": r1, "margin": margin, "pmin": pm2, "slack": slack1}


def bnb_scaled(dmax: I, key: str, sense: str, tol: float = 2e-3, max_iter: int = 6000000) -> tuple[float, int]:
    root: Box = ((0.0, 4.0), (0.0, 4.0), (0.0, 4.0), (0.0, dmax.hi))
    sgn = 1.0 if sense == "max" else -1.0

    def score(q: dict[str, I] | str) -> float:
        if q == UNKNOWN:
            return math.inf
        assert isinstance(q, dict)
        v = q[key]
        return v.hi if sense == "max" else -v.lo

    heap: list[tuple[float, int, Box]] = []
    heapq.heappush(heap, (-score(quantities_scaled(root)), 0, root))
    cnt, best, it = 1, -math.inf, 0
    while heap:
        negub, _, box = heap[0]
        if -negub - best <= tol or it >= max_iter:
            break
        heapq.heappop(heap)
        it += 1
        for child in split(box):
            qc = quantities_scaled(child)
            if qc == INFEASIBLE:
                continue
            sc = score(qc)
            if sc <= best:
                continue
            heapq.heappush(heap, (-sc, cnt, child))
            cnt += 1
            pt: Box = tuple(((lo + hi) / 2, (lo + hi) / 2) for lo, hi in child)
            qp = quantities_scaled(pt)
            if isinstance(qp, dict) and qp["slack"].lo >= 0.0:
                v = qp[key]
                best = max(best, v.lo if sense == "max" else -v.hi)
        if it % 100000 == 0:
            heap = [e for e in heap if -e[0] > best]
            heapq.heapify(heap)
    if it >= max_iter:
        raise RuntimeError(f"bnb_scaled did not converge for {key}")
    return (sgn * (max(-heap[0][0], best) if heap else best), it)


def delta2_law(num: int, den: int) -> None:
    """E_1 <= C delta^2 for all 0 < delta <= num/den, C = 30 sup(eps/delta) sup(rho1^2/delta) / (2 s0^2 (1 + sqrt(1 - x^2)) g1 F),
    with x = rho1(dmax)/s0, g1, F at dmax (monotone in delta, §6); g(x) = x^2 / (2 (1 + sqrt(1 - x^2)))."""
    dmax = I.exact(num, den)
    rootS: Box = ((0.0, 4.0), (0.0, 4.0), (0.0, 4.0), (0.0, dmax.hi))
    e1, n1 = certify(quantities_scaled, rootS, "eps1", "max")
    r1, n2 = certify(quantities_scaled, rootS, "r1", "max")
    mg, n3 = certify(quantities_scaled, rootS, "margin", "min", 0.05)
    pm, n4 = certify(quantities_scaled, rootS, "pmin", "min", 0.05)
    if mg <= 0.0 or pm <= 0.0:
        raise ValueError("Lemma C hypotheses fail on (0, dmax]")
    res = final_bound(dmax, verbose=False)
    mpmath.iv.dps = 30
    x = mpmath.iv.mpf([res["rho1"], res["rho1"]]) / mpmath.iv.sqrt(mpmath.iv.mpf(1) / 20)
    g1lo = res["g1"] * (1 - 1e-12)            # float() of a rigorous lower bound may round up by < 1 ulp: shrink
    Flo = res["F"] * (1 - 1e-12)
    denom = 2 * (mpmath.iv.mpf(1) / 20) * (1 + mpmath.iv.sqrt(1 - x * x)) * mpmath.iv.mpf([g1lo, g1lo]) \
        * mpmath.iv.mpf([Flo, Flo])
    C = 30 * mpmath.iv.mpf([e1, e1]) * mpmath.iv.mpf([r1, r1]) / denom
    assert C.b <= (mpmath.iv.mpf(54300)).a, "claim C <= 54300 fails"      # reviewer fix: asserted decimal ceiling
    print(f"delta^2 law on (0, {num}/{den}]: sup eps/delta <= {_up(e1, 5)}, sup rho1^2/delta <= {_up(r1, 5)}, "
          f"inf margin >= {_dn(mg, 5)}, inf pmin >= {_dn(pm, 5)}; g1 >= {_dn(res['g1'], 5)}, F >= {_dn(res['F'], 5)}, "
          f"x <= {_up(float(x.b), 5)};  E_1 <= C delta^2 with C <= {_up(float(C.b), 1)} (asserted: C <= 54300)  ({n1 + n2 + n3 + n4} boxes)", flush=True)


def main() -> None:
    args = sys.argv[1:]
    T2 = None
    if args and args[0] == "delta2":
        delta2_law(int(args[1]), int(args[2]))
        return
    claim = None
    if args and args[0] == "T":
        T2 = I.exact(int(args[1]), int(args[2]))
        args = args[3:]
    if len(args) >= 3 and args[-3] == "claim":
        claim = (int(args[-2]), int(args[-1]))
        args = args[:-3]
    if args:
        pairs = [(int(args[i]), int(args[i + 1])) for i in range(0, len(args), 2)]
    else:
        pairs = [(2, 1000), (3, 1000), (4, 1000), (42, 10000), (44, 10000), (45, 10000)]
    for num, den in pairs:
        final_bound(I.exact(num, den), T2=T2, claim=claim)


if __name__ == "__main__":
    main()
