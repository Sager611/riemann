"""cert_barrier.py — CERTIFIED lower bound on the first-order (region-based) charge of the translated ball piece
X_c = B(c,1/2) ∩ B(0,R), |c| = ell < sqrt(1/20) (so E_1(X_c) = 0), for the balanced pairing sigma = (+,+,-,-):
   charge(r, ell) = 15 * int_{|cos g| <= b/ell} (2/pi) sin^2 g * psi_r(ell cos g, ell) dg,   b = R^2 - 1/4 - ell^2,
where psi_r(s, ell) = normalised area of { n in S^2(d^perp) : s d + sqrt(ell^2 - s^2) n in F(r) }  (DERIV.md §6).
Inner certificate: cells (s-interval x spherical rectangle of n around v0, quadrant n1, n2 >= 0); a cell is certified by ONE witness
pair (x, y) = (A s_w, A t_w), s_w, t_w rational >= 0, with EXACT rational checks
   s^T G s <= R^2, t^T G t <= R^2, sigma ⊙ (s - t) >= 0, (s - t)^T G (s - t) >= 1
and an INTERVAL check (mpmath.iv) that |w ± d/2 - x|^2 <= 1 and |w ± d/2 - y|^2 <= 1 for every w in the cell. Then every w in the cell
lies in F(r): (x, y') with y' = x - (x - y)/|x - y| is a unit chord on the segment [x, y] inside the convex set C0 ∩ B(0,R) ∩ L_w with
the same sign pattern.  Symmetries (exact isometries of C0): e1 -> -e1, e2 -> -e2 (quadrant x 4); s -> -s with e1 <-> e2.
Inner products use G rational, d = A sigma / sqrt5, e1 = A(e_a - e_b)/sqrt(5/2), e2 = A(e_c - e_d)/sqrt(5/2), v0 = A 1.
Usage: python cert_barrier.py r_num r_den ell_num ell_den NS NT NP out.json"""
import sys
import json
from fractions import Fraction as Fr
import numpy as np
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_vendor"))
from mpmath import iv, mp  # noqa: E402
from scipy.optimize import minimize

iv.dps = 30
mp.dps = 30
rn, rd, ln, ld, NS, NT, NP, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
KS = [int(v) for v in sys.argv[9].split(",")] if len(sys.argv) > 9 else None
R2 = Fr(rn, rd)
ELL = Fr(ln, ld)
B = R2 - Fr(1, 4) - ELL * ELL
assert ELL * ELL < Fr(1, 20) and B > 0
GQ = [[Fr(5, 4) - Fr(1, 4) if i == j else Fr(-1, 4) for j in range(4)] for i in range(4)]
SIG = [1, 1, -1, -1]
GF = np.array([[float(GQ[i][j]) for j in range(4)] for i in range(4)])
evals, evecs = np.linalg.eigh(GF)
AF = evecs @ np.diag(np.sqrt(evals)) @ evecs.T      # float A (symmetric sqrt), only for searching
def fiv(f):
    f = Fr(f)
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


S5 = iv.sqrt(5)
S52 = iv.sqrt(iv.mpf(5) / 2)


def gdot(p, q):
    return sum(p[i] * GQ[i][j] * q[j] for i in range(4) for j in range(4))


def frame_coords(sv):
    """exact-ish coordinates of x = A sv in the orthonormal frame (d, v0, e1, e2) as intervals."""
    one = [1, 1, 1, 1]
    cd = gdot(sv, SIG)                    # <x, A sigma> ; <x,d> = cd / sqrt5
    cv = gdot(sv, one)                    # <x, v0>
    c1 = gdot(sv, [1, -1, 0, 0])          # <x, A(e_a - e_b)>
    c2 = gdot(sv, [0, 0, 1, -1])
    return [fiv(cd) / S5, fiv(cv), fiv(c1) / S52, fiv(c2) / S52]


def exact_checks(sv, tv):
    q = [sv[i] - tv[i] for i in range(4)]
    return (all(v >= 0 for v in sv + tv) and gdot(sv, sv) <= R2 and gdot(tv, tv) <= R2
            and all(SIG[i] * q[i] >= 0 for i in range(4)) and gdot(q, q) >= 1)


def lens_ok_cell(xc, yc, s_iv, th_iv, ph_iv):
    rho = iv.sqrt(fiv(ELL) ** 2 - s_iv ** 2)
    n0 = iv.cos(th_iv)
    st = iv.sin(th_iv)
    w = [s_iv, rho * n0, rho * st * iv.cos(ph_iv), rho * st * iv.sin(ph_iv)]
    for z in (xc, yc):
        for sg in (iv.mpf(1) / 2, -iv.mpf(1) / 2):
            tot = (w[0] + sg - z[0]) ** 2 + (w[1] - z[1]) ** 2 + (w[2] - z[2]) ** 2 + (w[3] - z[3]) ** 2
            if not (tot.b <= 1):
                return False
    return True


# frame vectors (float) for the search
DF = AF @ np.array(SIG, float) / np.sqrt(5)
V0F = AF @ np.ones(4)
E1F = AF @ np.array([1.0, -1, 0, 0]) / np.sqrt(2.5)
E2F = AF @ np.array([0, 0, 1.0, -1]) / np.sqrt(2.5)
r_f = float(R2)
Z00 = np.concatenate([np.linalg.solve(AF, V0F * np.sqrt(0.05) + DF / 2), np.linalg.solve(AF, V0F * np.sqrt(0.05) - DF / 2)])


def search(wf, z0):
    """maximise the min lens slack at w subject to chord constraints (margins), |x-y|^2 >= 1 + 2e-6."""
    def lens_slack(z):
        x, y = AF @ z[0:4], AF @ z[4:8]
        return np.array([1 - np.sum((wf + sg * DF / 2 - p) ** 2) for p in (x, y) for sg in (1.0, -1.0)])
    cons = [{"type": "ineq", "fun": lambda z: r_f - 1e-7 - z[0:4] @ GF @ z[0:4]},
            {"type": "ineq", "fun": lambda z: r_f - 1e-7 - z[4:8] @ GF @ z[4:8]},
            {"type": "ineq", "fun": lambda z: np.array(SIG) * (z[0:4] - z[4:8]) - 1e-8},
            {"type": "ineq", "fun": lambda z: (z[0:4] - z[4:8]) @ GF @ (z[0:4] - z[4:8]) - 1 - 2e-6},
            {"type": "ineq", "fun": lambda z: lens_slack(z) - z[8]}]
    best = None
    for start in (z0, Z00):
        if start is None:
            continue
        x0 = np.concatenate([np.clip(start, 0, 1), [0.0]])
        res = minimize(lambda z: -z[8], x0, method="SLSQP", bounds=[(0, 1)] * 8 + [(-1, 1)], constraints=cons,
                       options={"maxiter": 400, "ftol": 1e-13})
        if res.x[8] > -0.004 and (best is None or res.x[8] > best[8]):
            best = res.x
        if best is not None and best[8] > 0.02:
            break
    return best


def rational(z):
    return [Fr(int(round(max(v, 0.0) * 10 ** 10)), 10 ** 10) for v in z]


def try_cell(s_lo, s_hi, t_lo, t_hi, p_lo, p_hi, z0, depth):
    """returns (certified area fraction contributions, witness list, last z)."""
    sc, tc, pc = (s_lo + s_hi) / 2, (t_lo + t_hi) / 2, (p_lo + p_hi) / 2
    rho = np.sqrt(float(ELL) ** 2 - sc ** 2)
    n = np.cos(tc) * V0F + np.sin(tc) * (np.cos(pc) * E1F + np.sin(pc) * E2F)
    wf = sc * DF + rho * n
    z = search(wf, z0)
    if z is not None and z[8] > 0:
        sv, tv = rational(z[:4]), rational(z[4:8])
        if exact_checks(sv, tv):
            xc, yc = frame_coords(sv), frame_coords(tv)
            if lens_ok_cell(xc, yc, iv.mpf([s_lo, s_hi]), iv.mpf([t_lo, t_hi]), iv.mpf([p_lo, p_hi])):
                area = (p_hi - p_lo) * (np.cos(t_lo) - np.cos(t_hi))
                return area, [[s_lo, s_hi, t_lo, t_hi, p_lo, p_hi, [str(v) for v in sv], [str(v) for v in tv]]], z[:8]
    if depth >= 2 or z is None:
        return 0.0, [], z0
    area, wits, zl = 0.0, [], (z[:8] if z is not None else z0)
    tm, pm = (t_lo + t_hi) / 2, (p_lo + p_hi) / 2
    for (a, b_), (c_, d_) in [((t_lo, tm), (p_lo, pm)), ((t_lo, tm), (pm, p_hi)), ((tm, t_hi), (p_lo, pm)), ((tm, t_hi), (pm, p_hi))]:
        a2, w2, zl = try_cell(s_lo, s_hi, a, b_, c_, d_, zl, depth + 1)
        area += a2
        wits += w2
    return area, wits, zl


s_edges = np.linspace(0, float(B), NS + 1)
t_edges = np.linspace(0, np.radians(85), NT + 1)
p_edges = np.linspace(0, np.pi / 2, NP + 1)
rows, allw = [], []
for k in range(NS):
    s_lo, s_hi = float(s_edges[k]), float(s_edges[k + 1])
    if s_hi >= float(ELL) or (KS is not None and k not in KS):
        rows.append(0.0)
        continue
    area, zl = 0.0, None
    for i in range(NT):
        for j in range(NP):
            a, w, zl = try_cell(s_lo, s_hi, float(t_edges[i]), float(t_edges[i + 1]), float(p_edges[j]), float(p_edges[j + 1]), zl, 0)
            area += a
            allw += w
    frac = 4 * area / (4 * np.pi)            # quadrant symmetry x4, normalised by 4 pi
    rows.append(frac)
    print(f"s-cell [{s_lo:.4f},{s_hi:.4f}]: certified psi_low = {frac:.4f}  (witness cells so far {len(allw)})", flush=True)
if KS is not None:
    json.dump({"r": str(R2), "ell": str(ELL), "b": str(B), "NS": NS, "NT": NT, "NP": NP, "rows": {str(k): rows[k] for k in KS},
               "witnesses": allw}, open(OUT, "w"))
    sys.exit(0)
# integral lower bound with exact interval weights: measure of d with |<c^,d>| in [s_lo, s_hi]/ell (both signs)
tot = iv.mpf(0)
for k in range(NS):
    x1, x2 = iv.mpf(float(s_edges[k])) / fiv(ELL), iv.mpf(float(min(s_edges[k + 1], float(B)))) / fiv(ELL)
    if x2.a >= 1:
        continue
    F = lambda x: x * iv.sqrt(1 - x ** 2) + iv.asin(x)
    wgt = (F(x2) - F(x1)) * 2 / iv.pi      # both signs: 2 * (1/pi)[...]
    tot += wgt * iv.mpf(rows[k])
charge = 15 * tot
print(f"CERTIFIED charge lower bound r={R2} |c|={ELL}: {charge.a}  (rows {np.round(rows,4)})", flush=True)
json.dump({"r": str(R2), "ell": str(ELL), "b": str(B), "NS": NS, "NT": NT, "NP": NP, "psi_low": rows,
           "charge_lower": str(charge.a), "witnesses": allw}, open(OUT, "w"))

