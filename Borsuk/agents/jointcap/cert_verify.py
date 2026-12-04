"""cert_verify.py — independent verifier for cert_barrier.py witness files (CERTIFIED lower bound on Theorem L*'s charge of the
translated ball piece X_c = B(c,1/2) ∩ B(0,R), |c| = ell, over forced directions).  Trusted part: exact rationals + mpmath interval
arithmetic only; the float search in cert_barrier.py is untrusted.
Checks, for every witness cell [s_lo, s_hi, t_lo, t_hi, p_lo, p_hi, sv, tv] (sv, tv rational, x = A sv, y = A tv):
  (E) sv, tv >= 0; sv^T G sv <= R^2; tv^T G tv <= R^2; sigma ⊙ (sv - tv) >= 0; (sv - tv)^T G (sv - tv) >= 1      [exact]
  (I) for all w = s d + rho (cos t v0 + sin t (cos p e1 + sin p e2)), rho = sqrt(ell^2 - s^2), (s,t,p) in the cell:
      |w ± d/2 - x|^2 <= 1 and |w ± d/2 - y|^2 <= 1                                                         [interval]
  (G) 0 <= s_lo < s_hi <= b = R^2 - 1/4 - ell^2, s_hi < ell, 0 <= t_lo < t_hi <= pi, 0 <= p_lo < p_hi <= pi/2   [exact / interval]
  (D) cells of one s-row have disjoint interiors in (t, p); s-rows are disjoint intervals.
Then every such w lies in F(r) (DERIV.md §6; unit sub-chord of [x, y] from x, convexity), psi_r(s, ell) >= (1/pi) sum_cells area
for every s in the row (quadrant symmetry e1 -> -e1, e2 -> -e2 = coordinate swaps (12), (34), which fix C0, B(0,R), d, v0 and the
balanced pattern; area element sin t dt dp, sphere area 4 pi), psi_r(-s) = psi_r(s) by the swap (13)(24) (d -> -d, sigma -> -sigma),
and <c^, d> has density (2/pi) sqrt(1 - x^2) on [-1, 1] for d uniform on S^3 (decreasing in |x|), so with x = s/ell:
   charge >= 15 * sum_rows 2 (2/pi) (x_hi - x_lo) sqrt(1 - x_hi^2) * psi_low(row).
Usage: python cert_verify.py file1.json [file2.json ...]   (all files of one (r, ell) configuration)"""
import sys
import os
import json
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_vendor"))
from mpmath import iv  # noqa: E402

iv.dps = 40
G = [[Fr(1) if i == j else Fr(-1, 4) for j in range(4)] for i in range(4)]
SIG = [1, 1, -1, -1]


def gd(p, q):
    return sum(p[i] * G[i][j] * q[j] for i in range(4) for j in range(4))


def fiv(f):
    f = Fr(f)
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


S5, S52 = iv.sqrt(5), iv.sqrt(iv.mpf(5) / 2)


def frame(v):
    return [fiv(gd(v, SIG)) / S5, fiv(gd(v, [1, 1, 1, 1])), fiv(gd(v, [1, -1, 0, 0])) / S52, fiv(gd(v, [0, 0, 1, -1])) / S52]


args = sys.argv[1:]
R_OVERRIDE = None
if args and args[0].startswith("--r="):
    R_OVERRIDE = Fr(args[0][4:])                   # verify the same witnesses at another (smaller) R^2
    args = args[1:]
files = args
meta = None
cells = []
for fn in files:
    d = json.load(open(fn))
    m = (d["r"], d["ell"])
    assert meta is None or meta == m, "mixed configurations"
    meta = m
    cells += d["witnesses"]
R2, ELL = Fr(meta[0]), Fr(meta[1])
if R_OVERRIDE is not None:
    R2 = R_OVERRIDE
B = R2 - Fr(1, 4) - ELL * ELL
assert ELL * ELL < Fr(1, 20) and B > 0
PI = iv.pi
rows = {}
bad = 0
for c in cells:
    s_lo, s_hi, t_lo, t_hi, p_lo, p_hi = c[:6]
    sv, tv = [Fr(v) for v in c[6]], [Fr(v) for v in c[7]]
    q = [sv[i] - tv[i] for i in range(4)]
    okE = (all(v >= 0 for v in sv + tv) and gd(sv, sv) <= R2 and gd(tv, tv) <= R2 and all(SIG[i] * q[i] >= 0 for i in range(4))
           and gd(q, q) >= 1)
    okG = (0 <= Fr(s_lo) < Fr(s_hi) <= B and Fr(s_hi) < ELL and 0 <= t_lo < t_hi and iv.mpf(t_hi) <= PI and 0 <= p_lo < p_hi
           and iv.mpf(p_hi) <= PI / 2)
    okI = False
    if okE and okG:
        S, T, P = iv.mpf([s_lo, s_hi]), iv.mpf([t_lo, t_hi]), iv.mpf([p_lo, p_hi])
        rho = iv.sqrt(fiv(ELL) ** 2 - S ** 2)
        w = [S, rho * iv.cos(T), rho * iv.sin(T) * iv.cos(P), rho * iv.sin(T) * iv.sin(P)]
        okI = True
        for z in (frame(sv), frame(tv)):
            for sg in (iv.mpf(1) / 2, -iv.mpf(1) / 2):
                tot = (w[0] + sg - z[0]) ** 2 + (w[1] - z[1]) ** 2 + (w[2] - z[2]) ** 2 + (w[3] - z[3]) ** 2
                okI = okI and bool(tot.b <= 1)
    if not (okE and okG and okI):
        bad += 1
        continue
    rows.setdefault((s_lo, s_hi), []).append((t_lo, t_hi, p_lo, p_hi))
# (D) disjointness
keys = sorted(rows)
for a, b2 in zip(keys, keys[1:]):
    assert a[1] <= b2[0], "overlapping s-rows"
for k in keys:
    R = np.array(rows[k])
    for i in range(len(R)):
        o = (R[i, 0] < R[i + 1:, 1]) & (R[i + 1:, 0] < R[i, 1]) & (R[i, 2] < R[i + 1:, 3]) & (R[i + 1:, 2] < R[i, 3])
        assert not o.any(), f"overlapping cells in row {k}"
tot = iv.mpf(0)


out_rows = []
for k in keys:
    area = iv.mpf(0)
    for (t_lo, t_hi, p_lo, p_hi) in rows[k]:
        area += (iv.mpf(p_hi) - iv.mpf(p_lo)) * (iv.cos(iv.mpf(t_lo)) - iv.cos(iv.mpf(t_hi)))
    psi_low = iv.mpf(area.a) / PI
    x1, x2 = iv.mpf(k[0]) / fiv(ELL), iv.mpf(k[1]) / fiv(ELL)
    # density (2/pi) sqrt(1 - x^2) of <c^, d> is decreasing on [0, 1]: mass of +-[x1, x2] >= 2 (2/pi)(x2 - x1) sqrt(1 - x2^2)
    tot += 2 * (2 / PI) * (x2 - x1) * iv.sqrt(1 - x2 ** 2) * iv.mpf(psi_low.a)
    out_rows.append((k[0], k[1], float(psi_low.a), len(rows[k]), psi_low.a))
charge = 15 * tot


def fr_of(x):
    """exact rational value of the LOWER endpoint of an mpmath interval."""
    sign, man, exp, _ = x._mpi_[0]
    v = Fr(int(man)) * (Fr(2) ** exp if exp >= 0 else Fr(1, 2 ** (-exp)))
    return -v if sign else v


def down(x, k):
    """decimal string of the lower endpoint of x rounded DOWN to k places."""
    q = fr_of(x) * 10 ** k
    n = q.numerator // q.denominator
    return f"{n // 10 ** k}.{n % 10 ** k:0{k}d}"


for row in out_rows:
    print(f"  s in [{row[0]:.5f}, {row[1]:.5f}]: psi >= {down(row[4], 4)}  ({row[3]} cells)")
low = fr_of(charge.a)
print(f"r = {R2}, |c| = {ELL}, b = {B}: cells verified {len(cells) - bad}/{len(cells)}; CERTIFIED charge >= {down(charge.a, 6)}"
      f"  (exact: lower endpoint > 1: {low > 1})")

