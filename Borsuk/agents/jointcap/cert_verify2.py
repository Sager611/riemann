"""cert_verify2.py — trusted verifier for cert_box.py witness files: certified psi_low on 2-D boxes [s_lo,s_hi] x [l_lo,l_hi].
For every witness cell [s_lo,s_hi,l_lo,l_hi,t_lo,t_hi,p_lo,p_hi, s_w, t_w] (x = A s_w, y = A t_w), checks
  (E) exact: s_w, t_w >= 0; s_w^T G s_w <= R^2; t_w^T G t_w <= R^2; sigma ⊙ (s_w - t_w) >= 0; (s_w - t_w)^T G (s_w - t_w) >= 1;
  (I) intervals (mpmath, 40 digits): |w ± d/2 - z|^2 <= 1 for z = x, y and every w = s d + sqrt(l^2 - s^2)(cos t v0 + sin t (cos p e1 + sin p e2))
      with (s, l, t, p) in the cell;
  (G) 0 <= s_lo < s_hi < l_lo < l_hi, 0 <= t_lo < t_hi <= pi, 0 <= p_lo < p_hi <= pi/2;
  (D) cells of one box have pairwise interior-disjoint (t, p)-rectangles.
Soundness (DERIV.md §12 certificate, review_2 C4): every w of a verified cell is in Lens(x, y'), y' = x + (y - x)/|y - x|, so in F(r);
quadrant symmetry gives psi_r(s, l) >= (1/pi) * sum of cell areas for every (s, l) in the box.  Output: table JSON for cert_kstar.py
(psi_low as the exact rational value of the interval lower endpoint).
Usage: python cert_verify2.py grid out_table.json file1.json [file2.json ...]"""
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


def fr_lo(x):
    sign, man, exp, _ = x._mpi_[0]
    v = Fr(int(man)) * (Fr(2) ** exp if exp >= 0 else Fr(1, 2 ** (-exp)))
    return -v if sign else v


GRID, OUT, files = sys.argv[1], sys.argv[2], sys.argv[3:]
R2 = None
cells = []
for fn in files:
    d = json.load(open(fn))
    assert R2 is None or Fr(d["r"]) == R2
    R2 = Fr(d["r"])
    cells += d["witnesses"]
PI = iv.pi
boxes, bad = {}, 0
for c in cells:
    s_lo, s_hi, l_lo, l_hi, t_lo, t_hi, p_lo, p_hi = c[:8]
    sv, tv = [Fr(v) for v in c[8]], [Fr(v) for v in c[9]]
    q = [sv[i] - tv[i] for i in range(4)]
    okE = (all(v >= 0 for v in sv + tv) and gd(sv, sv) <= R2 and gd(tv, tv) <= R2 and all(SIG[i] * q[i] >= 0 for i in range(4))
           and gd(q, q) >= 1)
    okG = (0 <= Fr(s_lo) < Fr(s_hi) < Fr(l_lo) < Fr(l_hi) and 0 <= t_lo < t_hi and iv.mpf(t_hi) <= PI and 0 <= p_lo < p_hi
           and iv.mpf(p_hi) <= PI / 2)
    okI = False
    if okE and okG:
        S, L, T, P = iv.mpf([s_lo, s_hi]), iv.mpf([l_lo, l_hi]), iv.mpf([t_lo, t_hi]), iv.mpf([p_lo, p_hi])
        rho = iv.sqrt(L ** 2 - S ** 2)
        w = [S, rho * iv.cos(T), rho * iv.sin(T) * iv.cos(P), rho * iv.sin(T) * iv.sin(P)]
        okI = True
        for z in (frame(sv), frame(tv)):
            for sg in (iv.mpf(1) / 2, -iv.mpf(1) / 2):
                tot = (w[0] + sg - z[0]) ** 2 + (w[1] - z[1]) ** 2 + (w[2] - z[2]) ** 2 + (w[3] - z[3]) ** 2
                okI = okI and bool(tot.b <= 1)
    if not (okE and okG and okI):
        bad += 1
        continue
    boxes.setdefault((s_lo, s_hi, l_lo, l_hi), []).append((t_lo, t_hi, p_lo, p_hi))
table = {"r": str(R2), "grid": GRID, "psi_low": {}}
tot_cells = 0
for key, rects in boxes.items():
    Rm = np.array(rects)
    for i in range(len(Rm)):
        o = (Rm[i, 0] < Rm[i + 1:, 1]) & (Rm[i + 1:, 0] < Rm[i, 1]) & (Rm[i, 2] < Rm[i + 1:, 3]) & (Rm[i + 1:, 2] < Rm[i, 3])
        assert not o.any(), f"overlapping cells in box {key}"
    area = iv.mpf(0)
    for (t_lo, t_hi, p_lo, p_hi) in rects:
        area += (iv.mpf(p_hi) - iv.mpf(p_lo)) * (iv.cos(iv.mpf(t_lo)) - iv.cos(iv.mpf(t_hi)))
    psi = iv.mpf(area.a) / PI
    table["psi_low"][",".join(repr(float(v)) for v in key)] = str(fr_lo(psi))
    tot_cells += len(rects)
json.dump(table, open(OUT, "w"))
print(f"r = {R2}: cells verified {len(cells) - bad}/{len(cells)} in {len(boxes)} boxes -> {OUT}")

