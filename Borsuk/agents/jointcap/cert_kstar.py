"""cert_kstar.py — lower bound on Theorem L*'s balanced charge of X_★ = K_★ ∩ B̄(0,R) (DERIV.md §8, §13):
K_★ has support function h = 1/2 + P/16, P = Re z1^3 + Re z2^3 (z1 = u1 + i u2, z2 = u3 + i u4), constant width 1.
Data at d ∈ S³ (PROVED, §8): phi(d) = P(d)/16, |m(d)|^2 = (|∇P|^2 - 8 P^2)/256, |∇P|^2 = 9(|z1|^4 + |z2|^4).
Coordinates z1 = cos(eta) e^{i xi1}, z2 = sin(eta) e^{i xi2}: P = cos^3(eta) cos(3 xi1) + sin^3(eta) cos(3 xi2), uniform measure on S³ =
sin(eta) cos(eta) d eta d xi1 d xi2 / (2 pi^2); the data depend on (eta, cos 3xi1, cos 3xi2), so the reduced domain eta ∈ [0, pi/2],
xi1, xi2 ∈ [0, pi/3] carries weight (sin^2 eta_hi - sin^2 eta_lo) / N_xi^2 per cell (36 symmetric copies).
Forced (both ends of the d-chord in B̄(0,R)): |m|^2 + |phi| <= r - 1/4.  Charge >= 15 sum_cells weight * min_{boxes hit} psi_low(box).
Trusted arithmetic: endpoint cos/sin and weights from mpmath intervals, rounded outward to floats; cell images by float interval
arithmetic (monotone endpoints; products by 4-corner min/max; only IEEE +, -, *, / and sqrt, each correctly rounded), all bounds padded
outward by 1e-12 (>> accumulated double error of the ~30 operations on numbers of size <= 10); sums of nonnegative float products scaled by (1 - 1e-9).
Usage: python cert_kstar.py r_num r_den N_eta N_xi plan            -> plan_<r>.json (boxes hit by forced cells, with mass)
       python cert_kstar.py r_num r_den N_eta N_xi cert table.json -> certified charge"""
import sys
import os
import json
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_vendor"))
from mpmath import iv  # noqa: E402

iv.dps = 30
rn, rd, NE, NX, MODE = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
R2 = Fr(rn, rd)
B0 = R2 - Fr(1, 4)
PAD = 1e-12
GRID = os.environ.get("KSTAR_GRID", "coarse")
if GRID == "fine":
    S_EDGES = [float(Fr(k, 800)) for k in range(49)]        # |phi| boxes of width 1/800 up to 0.06
    L_EDGES = [float(Fr(32 + j, 400)) for j in range(45)]   # |m| boxes of width 1/400 from 0.08 to 0.19
else:
    S_EDGES = [float(Fr(k, 400)) for k in range(25)]        # |phi| boxes: [k/400, (k+1)/400], up to 0.06
    L_EDGES = [float(Fr(16 + j, 200)) for j in range(23)]   # |m| boxes: [0.08 + j/200, ...], up to 0.19


def out_lo(x):
    return np.nextafter(float(x.a), -np.inf)


def out_hi(x):
    return np.nextafter(float(x.b), np.inf)


eta = [iv.pi / 2 * iv.mpf(i) / NE for i in range(NE + 1)]
ce_lo = np.array([out_lo(iv.cos(e)) for e in eta]); ce_hi = np.array([out_hi(iv.cos(e)) for e in eta])
se_lo = np.array([out_lo(iv.sin(e)) for e in eta]); se_hi = np.array([out_hi(iv.sin(e)) for e in eta])
ce_lo = np.maximum(ce_lo, 0.0); se_lo = np.maximum(se_lo, 0.0)
cx = [iv.cos(iv.pi * iv.mpf(j) / NX) for j in range(NX + 1)]       # cos(3 xi_j), xi_j = (pi/3) j / NX
cx_lo = np.array([out_lo(v) for v in cx]); cx_hi = np.array([out_hi(v) for v in cx])
wq = []
for i in range(NE):
    w = iv.sin(eta[i + 1]) ** 2 - iv.sin(eta[i]) ** 2
    wq.append(max(0.0, out_lo(w)))
wq = np.array(wq)

# cell ranges (monotone on the cell): cos eta decreasing, sin eta increasing on [0, pi/2]; cos(3 xi) decreasing on [0, pi/3]
c_lo, c_hi = ce_lo[1:], ce_hi[:-1]           # per eta-cell
s_lo, s_hi = se_lo[:-1], se_hi[1:]
C_lo, C_hi = cx_lo[1:], cx_hi[:-1]           # per xi-cell


def imul(a_lo, a_hi, b_lo, b_hi):
    p = np.stack([a_lo * b_lo, a_lo * b_hi, a_hi * b_lo, a_hi * b_hi])
    return p.min(axis=0), p.max(axis=0)


SE, LE = np.array(S_EDGES), np.array(L_EDGES)
X1g, X2g = np.meshgrid(np.arange(NX), np.arange(NX), indexing="ij")
X1g, X2g = X1g.ravel(), X2g.ravel()


def chunk(e):
    """interval images of the cells eta-cell e x all (xi1, xi2) cells."""
    E = np.full(X1g.shape, e)
    X1, X2 = X1g, X2g
    c3_lo, c3_hi = c_lo[E] * c_lo[E] * c_lo[E], c_hi[E] * c_hi[E] * c_hi[E]
    s3_lo, s3_hi = s_lo[E] * s_lo[E] * s_lo[E], s_hi[E] * s_hi[E] * s_hi[E]
    a_lo, a_hi = imul(c3_lo, c3_hi, C_lo[X1], C_hi[X1])
    b_lo, b_hi = imul(s3_lo, s3_hi, C_lo[X2], C_hi[X2])
    P_lo, P_hi = a_lo + b_lo - PAD, a_hi + b_hi + PAD
    q_lo = (c_lo[E] * c_lo[E]) * (c_lo[E] * c_lo[E]) + (s_lo[E] * s_lo[E]) * (s_lo[E] * s_lo[E]) - PAD
    q_hi = (c_hi[E] * c_hi[E]) * (c_hi[E] * c_hi[E]) + (s_hi[E] * s_hi[E]) * (s_hi[E] * s_hi[E]) + PAD
    P2_lo = np.where((P_lo <= 0) & (P_hi >= 0), 0.0, np.minimum(P_lo * P_lo, P_hi * P_hi)) - PAD
    P2_hi = np.maximum(P_lo * P_lo, P_hi * P_hi) + PAD
    l2_lo = (9 * q_lo - 8 * P2_hi) / 256 - PAD
    l2_hi = (9 * q_hi - 8 * P2_lo) / 256 + PAD
    A_lo = np.where((P_lo <= 0) & (P_hi >= 0), 0.0, np.minimum(np.abs(P_lo), np.abs(P_hi))) / 16 - PAD
    A_hi = np.maximum(np.abs(P_lo), np.abs(P_hi)) / 16 + PAD
    A_lo = np.maximum(A_lo, 0.0)
    forced = (l2_hi + A_hi) <= float(B0) - PAD
    L_lo = np.sqrt(np.maximum(l2_lo, 0.0)) - PAD
    L_hi = np.sqrt(np.maximum(l2_hi, 0.0)) + PAD
    inside = forced & (A_hi <= S_EDGES[-1]) & (L_lo >= L_EDGES[0]) & (L_hi <= L_EDGES[-1])
    k_lo = np.maximum(np.searchsorted(SE, A_lo, side="right") - 1, 0)
    k_hi = np.searchsorted(SE, A_hi, side="left") - 1
    j_lo = np.maximum(np.searchsorted(LE, L_lo, side="right") - 1, 0)
    j_hi = np.searchsorted(LE, L_hi, side="left") - 1
    wt = np.full(X1g.shape, wq[e] / NX ** 2)
    return forced, inside, k_lo, k_hi, j_lo, j_hi, wt


if MODE == "plan":
    mass, fm, im, spk, spj = {}, 0.0, 0.0, 0, 0
    for e in range(NE):
        forced, inside, k_lo, k_hi, j_lo, j_hi, wt = chunk(e)
        fm += wt[forced].sum()
        im += wt[inside].sum()
        for idx in np.nonzero(inside)[0]:
            spk, spj = max(spk, k_hi[idx] - k_lo[idx]), max(spj, j_hi[idx] - j_lo[idx])
            for k in range(k_lo[idx], k_hi[idx] + 1):
                for j in range(j_lo[idx], j_hi[idx] + 1):
                    mass[(k, j)] = mass.get((k, j), 0.0) + wt[idx]
    print(f"r = {R2}: forced mass {fm:.4f}, inside grid {im:.4f}; max box span k {spk}, j {spj}", flush=True)
    boxes = sorted(mass, key=lambda kj: -mass[kj])
    json.dump({"r": str(R2), "grid": GRID, "boxes": [[k, j, S_EDGES[k], S_EDGES[k + 1], L_EDGES[j], L_EDGES[j + 1], mass[(k, j)]] for k, j in boxes]},
              open(f"plan_{float(R2)}_{GRID}.json", "w"))
    print(f"plan: {len(boxes)} boxes", flush=True)
    sys.exit(0)
# cert mode
tab = json.load(open(sys.argv[6]))
assert Fr(tab["r"]) == R2 and tab.get("grid", "coarse") == GRID
PSI = np.zeros((len(S_EDGES) - 1, len(L_EDGES) - 1))
for key, val in tab["psi_low"].items():
    sl, sh, ll, lh = [float(v) for v in key.split(",")]
    k, j = S_EDGES.index(sl), L_EDGES.index(ll)
    assert S_EDGES[k + 1] == sh and L_EDGES[j + 1] == lh
    f = Fr(val)
    x = float(f)
    if Fr(x) > f:
        x = np.nextafter(x, 0.0)
    PSI[k, j] = max(0.0, x)
import math
terms = []
for e in range(NE):
    forced, inside, k_lo, k_hi, j_lo, j_hi, wt = chunk(e)
    idxs = np.nonzero(inside)[0]
    if len(idxs) == 0:
        continue
    pc = np.array([PSI[k_lo[i]:k_hi[i] + 1, j_lo[i]:j_hi[i] + 1].min() for i in idxs])
    terms.extend((wt[idxs] * pc).tolist())
charge = 15 * math.fsum(terms) * (1 - 1e-9)
print(f"r = {R2}: N_eta = {NE}, N_xi = {NX}: CERTIFIED charge(X_star) >= {math.floor(charge * 1e6) / 1e6:.6f} (rounded down)  (> 1: {charge > 1})", flush=True)

