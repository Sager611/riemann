"""Interval certificate for the Hopf barrier, v2 (agent cap2).  See hopf_cert.py for the statement; this version is faster:
per witness w the scalars a_j = <w, d_j>, g_j = (<i w, d_j>, <j w, d_j>, <k w, d_j>) are enclosed once (mpmath intervals),
and over an iota-cell the linear form <iota, g_j> is bounded below by <iota_c, g_j> - |g_j| * D, where D is a rigorous upper
bound of max |iota - iota_c| over the cell (interval arithmetic).  Children first retry the parent's witness.
Conditions certified for every iota in the cell (d_j = V_k - V_j, j != k):
   a_j > 0                                  (x^ = w in the open cell k)
   cos(th_r) a_j + sin(th_r) <iota, g_j> > 0  (y^ = cos th_r w + sin th_r iota w in the open cell k)
Usage: ... python hopf_cert2.py e1|block r_num r_den NZ NPHI DEPTH
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction

import numpy as np
from mpmath import iv, mp
from scipy.optimize import linprog

mp.dps = 25
iv.dps = 25
EPS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
VF = np.zeros((5, 4))
VF[0, 0] = 1.0
for _k in range(4):
    VF[_k + 1] = [-0.25, *(np.sqrt(5) / 4 * np.array(EPS[_k]))]
assert np.allclose(VF @ VF.T, 1.25 * np.eye(5) - 0.25)
S5 = iv.sqrt(5)


def v_iv(k: int) -> list:
    if k == 0:
        return [iv.mpf(1), iv.mpf(0), iv.mpf(0), iv.mpf(0)]
    e = EPS[k - 1]
    return [iv.mpf(-1) / 4] + [S5 / 4 * e[a] for a in range(3)]


VI = [v_iv(k) for k in range(5)]
DI = {(k, j): [VI[k][a] - VI[j][a] for a in range(4)] for k in range(5) for j in range(5) if j != k}


def lmul_units(w: list) -> list:
    w0, w1, w2, w3 = w
    return [[-w1, w0, -w3, w2], [-w2, w3, w0, -w1], [-w3, -w2, w1, w0]]


def lmul_float(io: np.ndarray) -> np.ndarray:
    a1, a2, a3 = io
    return np.array([[0, -a1, -a2, -a3], [a1, 0, -a3, a2], [a2, a3, 0, -a1], [a3, -a2, a1, 0]])


def fr(q: Fraction):
    return iv.mpf(q.numerator) / q.denominator


class Witness:
    def __init__(self, w: np.ndarray, k: int):
        wq = [Fraction(float(x)).limit_denominator(10 ** 9) for x in w]
        wi = [fr(q) for q in wq]
        self.wi = wi
        units = lmul_units(wi)
        self.k = k
        self.a = []
        self.g = []
        self.gn = []
        self.ok = True
        for j in range(5):
            if j == k:
                continue
            d = DI[(k, j)]
            a = sum(wi[t] * d[t] for t in range(4))
            if not a.a > 0:
                self.ok = False
            g = [sum(units[e][t] * d[t] for t in range(4)) for e in range(3)]
            self.a.append(a)
            self.g.append(g)
            self.gn.append(iv.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2))


def find_witness(io_c: np.ndarray, k: int, cth: float, sth: float) -> Witness | None:
    M2 = cth * np.eye(4) + sth * lmul_float(io_c)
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
    if res.status != 0 or -res.fun <= 1e-7:
        return None
    W = Witness(res.x[:4], k)
    return W if W.ok else None


class Cell:
    def __init__(self, z1: Fraction, z2: Fraction, p1: Fraction, p2: Fraction):
        self.b = (z1, z2, p1, p2)
        zc = (z1 + z2) / 2
        pc = (p1 + p2) / 2
        zci = fr(zc)
        sci = iv.sqrt(1 - zci * zci)
        pci = fr(pc)
        self.ioc = [sci * iv.cos(pci), sci * iv.sin(pci), zci]
        self.ioc_f = np.array([float(x.mid) for x in self.ioc])
        # D >= max |iota - iota_c|: |iota - iota_c|^2 <= (s - s_c)^2 + (z - z_c)^2 + s s_c (phi - phi_c)^2, s <= 1
        def s_of(q: Fraction):
            qi = fr(q)
            return iv.sqrt(1 - qi * qi)
        cands = [abs(s_of(z1) - sci), abs(s_of(z2) - sci)]
        if z1 <= 0 <= z2:
            cands.append(abs(1 - sci))
        ds = cands[0]
        for x in cands[1:]:
            ds = iv.mpf([0, max(ds.b, x.b)])
        dz = fr((z2 - z1) / 2)
        dp = fr((p2 - p1) / 2)
        zmin2 = Fraction(0) if z1 <= 0 <= z2 else min(z1 * z1, z2 * z2)
        smax = iv.sqrt(1 - fr(zmin2))
        self.D = iv.sqrt(ds * ds + dz * dz + smax * sci * dp * dp).b
        self.split_z = bool((ds * ds + dz * dz).b >= (smax * sci * dp * dp).b)

    def area(self) -> Fraction:
        z1, z2, p1, p2 = self.b
        return (z2 - z1) * max(Fraction(0), min(p2, TWO_PI_LO) - p1)

    def split(self) -> list:
        """anisotropic bisection along the direction of larger angular extent (poles: z only)."""
        z1, z2, p1, p2 = self.b
        if self.split_z:
            zm = (z1 + z2) / 2
            return [Cell(z1, zm, p1, p2), Cell(zm, z2, p1, p2)]
        pm = (p1 + p2) / 2
        return [Cell(z1, z2, p1, pm), Cell(z1, z2, pm, p2)]


TWO_PI_LO = Fraction(6283185307, 10 ** 9)
PHIMAX = Fraction(710, 113)  # > 2 pi
FOUR_PI_HI = Fraction(1256637062, 10 ** 8)  # > 4 pi


def check(W: Witness, C: Cell, cthi, sthi) -> bool:
    D = iv.mpf(C.D)
    for a, g, gn in zip(W.a, W.g, W.gn):
        lin = C.ioc[0] * g[0] + C.ioc[1] * g[1] + C.ioc[2] * g[2] - gn * D
        val = cthi * a + sthi * lin
        if not val.a > 0:
            return False
    return True


def certify(C: Cell, ks: list, depth: int, parentW: dict, cthi, sthi, cth: float, sth: float, stats: dict) -> Fraction:
    """returns certified area of C (for the union over ks: a cell counts if some k in ks certifies it)."""
    for k in ks:
        W = parentW.get(k)
        if W is not None and check(W, C, cthi, sthi):
            return C.area()
    neww = {}
    for k in ks:
        stats["lp"] += 1
        W = find_witness(C.ioc_f, k, cth, sth)
        if W is not None:
            neww[k] = W
            if check(W, C, cthi, sthi):
                return C.area()
    if stats.get("prune") and not neww:
        return Fraction(0)  # lower-bound mode: centre not captured -> give the cell up (no refinement)
    if depth == 0:
        stats["fail"] += 1
        stats["fail_area"] += C.area()
        if stats["fail"] <= 12:
            print(f"    fail leaf z in [{float(C.b[0]):.4f},{float(C.b[1]):.4f}] phi in [{float(C.b[2]):.4f},{float(C.b[3]):.4f}]",
                  flush=True)
        return Fraction(0)
    pw = dict(parentW)
    pw.update(neww)
    return sum((certify(ch, ks, depth - 1, pw, cthi, sthi, cth, sth, stats) for ch in C.split()), Fraction(0))


def main() -> None:
    mode = sys.argv[1]
    rq = Fraction(int(sys.argv[2]), int(sys.argv[3]))
    nz, nphi, depth = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    ri = fr(rq)
    cq = 1 - 1 / (2 * rq)
    cthi = fr(cq)
    sthi = iv.sqrt(ri - iv.mpf(1) / 4) / ri
    cth, sth = float(cq), float(sthi.mid)
    print(f"r = {rq} ({float(rq):.6f}); chord angle th_r = {np.degrees(np.arccos(cth)):.6f} deg; mode {mode}", flush=True)
    zs = [Fraction(-1) + Fraction(2 * i, nz) for i in range(nz + 1)]
    ps = [PHIMAX * Fraction(i, nphi) for i in range(nphi + 1)]
    cells = [Cell(zs[a], zs[a + 1], ps[b], ps[b + 1]) for a in range(nz) for b in range(nphi)]
    t0 = time.time()
    if mode == "e1":
        tot = Fraction(0)
        for k in range(5):
            stats = {"lp": 0, "fail": 0, "fail_area": Fraction(0), "prune": True}
            area = sum((certify(C, [k], depth, {}, cthi, sthi, cth, sth, stats) for C in cells), Fraction(0))
            frac = area / FOUR_PI_HI
            tot += frac
            print(f"  cell {k}: certified area {float(area):.6f}, fraction >= {float(frac):.6f}  (LPs {stats['lp']}, "
                  f"{time.time() - t0:.0f} s)", flush=True)
        print(f"CERTIFIED LOWER BOUND: E_1(Hopf at r = {rq}) >= {float(tot):.6f}" + ("  > 1" if tot > 1 else "  (not > 1)"))
    else:
        stats = {"lp": 0, "fail": 0, "fail_area": Fraction(0)}
        area = sum((certify(C, list(range(5)), depth, {}, cthi, sthi, cth, sth, stats) for C in cells), Fraction(0))
        print(f"BLOCK: certified area {float(area):.6f} of 4 pi = 12.566371; uncovered leaves {stats['fail']} "
              f"(area {float(stats['fail_area']):.3e}); LPs {stats['lp']}; {time.time() - t0:.0f} s")
        print("CERTIFIED: every central fan has a cell holding a Hopf chord" if stats["fail"] == 0 else "NOT certified")


if __name__ == "__main__":
    main()
