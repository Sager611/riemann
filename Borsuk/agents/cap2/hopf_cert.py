"""Interval certificate for the Hopf barrier (agent cap2).

Claim checked: for r rational, every iota in a certified cell G of S^2 (imaginary unit quaternions) lies in Om_k, i.e. the
left-iota Hopf circle family has two points x^ = w and y^ = cos(th) w + sin(th) iota w (circle separation th = th_r =
pi - 2 atan(2 sqrt(r - 1/4)), the angle of every Hopf chord) both in the INTERIOR of the fixed cell k of the regular simplex
fan.  (x^, y^) is then the direction pair of the Hopf chord (sqrt(r) x^, sqrt(r) y^): length 1, ends on |x| = sqrt(r).
Fan: V_0 = (1,0,0,0), V_k = (-1/4, (sqrt5/4) eps_k), eps in {(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}; cell k = {<v, V_k - V_j> >= 0}.
Reduction (proved in HOPF.md): P(cell k of a Haar-random fan holds a Hopf chord) = area(Om_k)/(4 pi), so
  E_1(Hopf_r) >= sum_k (certified area of Om_k)/(4 pi),   and   U_k Om_k = S^2  <=>  every fan has a bad cell.
Grid: equal-area cells [z1,z2] x [phi1,phi2] (area (z2-z1)(phi2-phi1)), iota = (s cos phi, s sin phi, z), s = sqrt(1-z^2).
Witness w: rational vector from a float LP at the cell centre (max margin); verification in mpmath interval arithmetic.
Usage:
  ... python hopf_cert.py e1 r_num r_den NZ NPHI DEPTH      (certify each Om_k separately, report sum of areas / 4 pi)
  ... python hopf_cert.py block r_num r_den NZ NPHI DEPTH   (certify that every cell lies in some Om_k)
"""
from __future__ import annotations

import sys
from fractions import Fraction

import numpy as np
from mpmath import iv, mp
from scipy.optimize import linprog

mp.dps = 30
iv.dps = 30

EPS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


def v_float() -> np.ndarray:
    V = np.zeros((5, 4))
    V[0, 0] = 1.0
    for k in range(4):
        V[k + 1] = [-0.25, *(np.sqrt(5) / 4 * np.array(EPS[k]))]
    return V


VF = v_float()
assert np.allclose(VF @ VF.T, 1.25 * np.eye(5) - 0.25)
S5 = iv.sqrt(5)


def v_iv(k: int) -> list:
    if k == 0:
        return [iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0)]
    e = EPS[k - 1]
    return [iv.mpf(-0.25)] + [S5 / 4 * e[a] for a in range(3)]


VI = [v_iv(k) for k in range(5)]
DI = {(k, j): [VI[k][a] - VI[j][a] for a in range(4)] for k in range(5) for j in range(5) if j != k}

# quaternion units acting on the left: i w, j w, k w for w = (w0, w1, w2, w3)


def lmul_units(w: list) -> list:
    w0, w1, w2, w3 = w
    iw = [-w1, w0, -w3, w2]
    jw = [-w2, w3, w0, -w1]
    kw = [-w3, -w2, w1, w0]
    return [iw, jw, kw]


def lmul_float(iota: np.ndarray) -> np.ndarray:
    a1, a2, a3 = iota
    return np.array([[0, -a1, -a2, -a3], [a1, 0, -a3, a2], [a2, a3, 0, -a1], [a3, -a2, a1, 0]])


def theta_r(rq: Fraction) -> tuple:
    """cos th_r = 1 - 1/(2r) (exact), sin th_r = sqrt(r - 1/4)/r  (th_r = pi - 2 atan(2c), c = sqrt(r - 1/4))."""
    r = iv.mpf(rq.numerator) / rq.denominator
    cq = 1 - 1 / (2 * rq)
    cth = iv.mpf(cq.numerator) / cq.denominator
    sth = iv.sqrt(r - iv.mpf(1) / 4) / r
    return cth, sth, float(np.arccos(float(cq)))


def witness(iota: np.ndarray, k: int, cth: float, sth: float) -> np.ndarray | None:
    L = lmul_float(iota)
    M2 = cth * np.eye(4) + sth * L
    rows = []
    for j in range(5):
        if j == k:
            continue
        d = VF[k] - VF[j]
        d = d / np.linalg.norm(d)
        rows.append(d)
        rows.append(d @ M2)
    A = np.array(rows)
    res = linprog(np.array([0, 0, 0, 0, -1.0]), A_ub=np.hstack([-A, np.ones((8, 1))]), b_ub=np.zeros(8),
                  bounds=[(-1, 1)] * 4 + [(None, 1)], method="highs")
    if res.status != 0 or -res.fun <= 1e-9:
        return None
    return res.x[:4]


def iota_box(z1: Fraction, z2: Fraction, p1: Fraction, p2: Fraction) -> list:
    z = iv.mpf([iv.mpf(z1.numerator) / z1.denominator, iv.mpf(z2.numerator) / z2.denominator])
    zl, zu = z1, z2
    # z^2 enclosure without dependency loss
    lo = Fraction(0) if (zl <= 0 <= zu) else min(zl * zl, zu * zu)
    hi = max(zl * zl, zu * zu)
    z2i = iv.mpf([iv.mpf(lo.numerator) / lo.denominator, iv.mpf(hi.numerator) / hi.denominator])
    s = iv.sqrt(1 - z2i)
    ph = iv.mpf([iv.mpf(p1.numerator) / p1.denominator, iv.mpf(p2.numerator) / p2.denominator])
    return [s * iv.cos(ph), s * iv.sin(ph), z]


def certify_cell(box: tuple, k: int, cthi, sthi, cth: float, sth: float) -> bool:
    z1, z2, p1, p2 = box
    zc = float((z1 + z2) / 2)
    pc = float((p1 + p2) / 2)
    sc = np.sqrt(max(0.0, 1 - zc * zc))
    io_c = np.array([sc * np.cos(pc), sc * np.sin(pc), zc])
    w = witness(io_c, k, cth, sth)
    if w is None:
        return False
    wq = [Fraction(float(x)).limit_denominator(10 ** 9) for x in w]
    wi = [iv.mpf(q.numerator) / q.denominator for q in wq]
    io = iota_box(z1, z2, p1, p2)
    units = lmul_units(wi)
    for j in range(5):
        if j == k:
            continue
        d = DI[(k, j)]
        a = sum(wi[t] * d[t] for t in range(4))
        if not a.a > 0:
            return False
        g = [sum(units[e][t] * d[t] for t in range(4)) for e in range(3)]
        val = cthi * a + sthi * (io[0] * g[0] + io[1] * g[1] + io[2] * g[2])
        if not val.a > 0:
            return False
    return True


def run(mode: str, rq: Fraction, nz: int, nphi: int, depth: int) -> None:
    cthi, sthi, th = theta_r(rq)
    cth, sth = float(cthi.mid), float(sthi.mid)
    print(f"r = {rq} = {float(rq):.6f}, theta_r = {np.degrees(th):.6f} deg", flush=True)
    # phi range: [0, PHIMAX] with PHIMAX rational >= 2 pi (cells beyond 2 pi duplicate; we only count phi < 2pi*)
    PHIMAX = Fraction(710, 113)  # 6.28318584 > 2 pi = 6.28318531; overlap of 5e-7 counted only once below
    zs = [Fraction(-1) + Fraction(2 * i, nz) for i in range(nz + 1)]
    ps = [PHIMAX * Fraction(i, nphi) for i in range(nphi + 1)]
    boxes = [(zs[a], zs[a + 1], ps[b], ps[b + 1]) for a in range(nz) for b in range(nphi)]
    two_pi_lo = Fraction(6283185307, 10 ** 9)  # < 2 pi
    def area(box: tuple) -> Fraction:
        z1, z2, p1, p2 = box
        p2c = min(p2, two_pi_lo)
        return (z2 - z1) * max(Fraction(0), p2c - p1)
    if mode == "e1":
        tot = Fraction(0)
        for k in range(5):
            cert = Fraction(0)
            stack = [(b, 0) for b in boxes]
            while stack:
                b, dpt = stack.pop()
                if certify_cell(b, k, cthi, sthi, cth, sth):
                    cert += area(b)
                elif dpt < depth:
                    z1, z2, p1, p2 = b
                    zm, pm = (z1 + z2) / 2, (p1 + p2) / 2
                    stack += [((z1, zm, p1, pm), dpt + 1), ((zm, z2, p1, pm), dpt + 1), ((z1, zm, pm, p2), dpt + 1),
                              ((zm, z2, pm, p2), dpt + 1)]
            frac = cert / (4 * Fraction(314159266, 10 ** 8))  # 4 pi upper bound -> lower bound on the fraction
            tot += frac
            print(f"  cell {k}: certified area >= {float(cert):.6f}, fraction >= {float(frac):.6f}", flush=True)
        print(f"CERTIFIED: E_1(Hopf_r) >= {float(tot):.6f}  ({'> 1' if tot > 1 else '<= 1: not enough'})", flush=True)
    else:
        uncovered = Fraction(0)
        stack = [(b, 0) for b in boxes]
        nfail = 0
        while stack:
            b, dpt = stack.pop()
            ok = any(certify_cell(b, k, cthi, sthi, cth, sth) for k in range(5))
            if ok:
                continue
            if dpt < depth:
                z1, z2, p1, p2 = b
                zm, pm = (z1 + z2) / 2, (p1 + p2) / 2
                stack += [((z1, zm, p1, pm), dpt + 1), ((zm, z2, p1, pm), dpt + 1), ((z1, zm, pm, p2), dpt + 1),
                          ((zm, z2, pm, p2), dpt + 1)]
            else:
                uncovered += area(b)
                nfail += 1
        print(f"BLOCK: uncovered area {float(uncovered):.3e} in {nfail} cells "
              f"({'CERTIFIED: every fan has a bad cell' if nfail == 0 else 'not certified'})", flush=True)


if __name__ == "__main__":
    run(sys.argv[1], Fraction(int(sys.argv[2]), int(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
