"""Interval certificate: E_1 > 1 for the REVERSAL-CLOSED Lemma-M family "Hopf field on a cap" (agent cap2; BARRIER2.md).
Family: left-i Hopf chords x = c i u + u/2, y = c i u - u/2 with index u in D = cap(1, rho), rho = atan2(1, 2c), c = sqrt(r - 1/4).
Reduction (BARRIER2.md): iota' uniform on S^2, g uniform on S^3, independent;
   P(cell 0 bad) = E_iota'[ vol(N_rho(K(iota'))) ] / (2 pi^2),  K(iota') = indices u whose left-iota' chord lies in T_0,
   E_1 = 5 P(cell 0 bad).
Witnesses in ENDPOINT form (as hopf_cert2.py, cell k = 0): w with <w, d_j> > 0 and <cos th w + sin th iota' w, d_j> > 0 for all
iota' in the cell; then u(iota') = e^{-iota' alpha} w^ lies in K(iota') (alpha = (pi - th)/2).  Two such witnesses w1, w2 give
two points of K(iota') at the FIXED angle l = angle(w1, w2) (left multiplication is an isometry), hence (K(iota') a pointed convex
cone) the segment between them, and vol N_rho(K) >= V(rho) + pi l sin^2 rho  (V(rho) = pi(2 rho - sin 2 rho), sin^2 rho = 1/(4r),
sin 2 rho = c/r; l <= pi; l >= chord |w1^ - w2^|).
Usage: ... python hopfcap_cert.py r_num r_den NZ NPHI DEPTH
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction

import numpy as np
from mpmath import iv, mp
from scipy.optimize import linprog

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from hopf_cert2 import VF, Cell, FOUR_PI_HI, PHIMAX, Witness, check, fr, lmul_float  # noqa: E402

mp.dps = 25
iv.dps = 25


def end_cone(io: np.ndarray, cth: float, sth: float) -> np.ndarray:
    M2 = cth * np.eye(4) + sth * lmul_float(io)
    rows = []
    for j in range(1, 5):
        d = VF[0] - VF[j]
        d = d / np.linalg.norm(d)
        rows.append(d)
        rows.append(d @ M2)
    return np.array(rows)


def pairs(io: np.ndarray, cth: float, sth: float) -> list:
    A = end_cone(io, cth, sth)
    res = linprog(np.array([0, 0, 0, 0, -1.0]), A_ub=np.hstack([-A, np.ones((8, 1))]), b_ub=np.zeros(8),
                  bounds=[(-1, 1)] * 4 + [(None, 1)], method="highs")
    if res.status != 0 or -res.fun <= 1e-7:
        return []
    u0 = res.x[:4]
    tmax = -res.fun
    u0n = u0 / np.linalg.norm(u0)
    B = np.linalg.svd(u0.reshape(1, 4))[2][1:]
    out = []
    for frac in (0.6, 0.35, 0.15):
        best = None
        for e in B:
            ends = []
            for sgn in (1, -1):
                r2 = linprog(-sgn * e, A_ub=-A, b_ub=-frac * tmax * np.ones(8), A_eq=u0n.reshape(1, 4),
                             b_eq=np.array([np.linalg.norm(u0)]), bounds=[(-3, 3)] * 4, method="highs")
                if r2.status == 0:
                    ends.append(r2.x)
            if len(ends) == 2:
                a, b = ends
                ang = np.linalg.norm(a / np.linalg.norm(a) - b / np.linalg.norm(b))
                if best is None or ang > best[0]:
                    best = (ang, a, b)
        if best is not None:
            out.append((best[1], best[2]))
    out.append((u0, None))
    return out


def seg_len(W1: Witness, W2: Witness):
    w1, w2 = W1.wi, W2.wi
    n1 = iv.sqrt(sum(x * x for x in w1))
    n2 = iv.sqrt(sum(x * x for x in w2))
    return iv.sqrt(sum((w1[t] / n1 - w2[t] / n2) ** 2 for t in range(4)))


def certify(C: Cell, depth: int, cthi, sthi, cth: float, sth: float, inherited: list, stats: dict) -> list:
    # 1) reuse inherited witness pairs
    for (W1, W2, l) in inherited:
        if check(W1, C, cthi, sthi) and (W2 is None or check(W2, C, cthi, sthi)):
            return [(C.area(), l, (W1, W2, l))]
    stats["lp"] += 1
    cands = pairs(C.ioc_f, cth, sth)
    if not cands:
        return []
    single = None
    newpairs = []
    for w1, w2 in cands:
        W1 = Witness(w1, 0)
        if not W1.ok:
            continue
        if w2 is None:
            if check(W1, C, cthi, sthi):
                single = (W1, None, iv.mpf(0))
            continue
        W2 = Witness(w2, 0)
        if not W2.ok:
            continue
        l = iv.mpf(seg_len(W1, W2).a)
        newpairs.append((W1, W2, l))
        if check(W1, C, cthi, sthi) and check(W2, C, cthi, sthi):
            return [(C.area(), l, (W1, W2, l))]
    if depth == 0:
        return [(C.area(), iv.mpf(0), single)] if single is not None else []
    out = []
    inh = newpairs + ([single] if single is not None else [])
    for ch in C.split():
        out += certify(ch, depth - 1, cthi, sthi, cth, sth, inh, stats)
    return out


def main() -> None:
    rq = Fraction(int(sys.argv[1]), int(sys.argv[2]))
    nz, nphi, depth = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    ri = fr(rq)
    ci = iv.sqrt(ri - iv.mpf(1) / 4)
    cq = 1 - 1 / (2 * rq)
    cthi = fr(cq)
    sthi = ci / ri
    cth, sth = float(cq), float(sthi.mid)
    rho = iv.atan2(iv.mpf(1), 2 * ci)
    Vr = iv.pi * (2 * rho - ci / ri)
    s2 = 1 / (4 * ri)
    print(f"r = {rq}: c = {float(ci.mid):.6f}, rho = {float(rho.mid) * 180 / np.pi:.4f} deg, V(rho) = {float(Vr.mid):.6f}, "
          f"pi sin^2 rho = {float((iv.pi * s2).mid):.6f}", flush=True)
    zs = [Fraction(-1) + Fraction(2 * i, nz) for i in range(nz + 1)]
    ps = [PHIMAX * Fraction(i, nphi) for i in range(nphi + 1)]
    cells = [Cell(zs[a], zs[a + 1], ps[b], ps[b + 1]) for a in range(nz) for b in range(nphi)]
    stats = {"lp": 0}
    t0 = time.time()
    total = iv.mpf(0)
    area_cert = Fraction(0)
    lsum = 0.0
    for C in cells:
        for area, l, _ in certify(C, depth, cthi, sthi, cth, sth, [], stats):
            area_cert += area
            lsum += float(area) * float(l.a)
            total += fr(area) * (Vr + iv.pi * s2 * l)
    P = total / (fr(FOUR_PI_HI) * 2 * iv.pi ** 2)
    E1 = 5 * P
    print(f"certified iota'-area {float(area_cert):.6f} (fraction >= {float(area_cert / FOUR_PI_HI):.4f}); area-weighted mean "
          f"segment length {lsum / max(float(area_cert), 1e-12):.4f}; LP rounds {stats['lp']}; {time.time() - t0:.0f} s")
    print(f"CERTIFIED LOWER BOUND: E_1(Hopf on cap, r = {rq}) >= {float(E1.a):.6f}" + ("  > 1" if E1.a > 1 else "  (not > 1)"))


if __name__ == "__main__":
    main()
