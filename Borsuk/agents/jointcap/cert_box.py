"""cert_box.py — untrusted witness search for 2-D (s, ell) boxes (X_★ certificate, DERIV.md §13): for each box
[s_lo,s_hi] x [l_lo,l_hi] and each (theta, phi)-cell of n = cos t v0 + sin t (cos p e1 + sin p e2) (quadrant, theta <= 85 deg, 2 bisection
levels) find one rational sigma-admissible chord (A s_w, A t_w) with |x-y| >= 1 whose lens contains EVERY w = s d + sqrt(l^2 - s^2) n of
the 4-D cell (interval check).  Verified independently by cert_verify2.py.
Usage: python cert_box.py r_num r_den plan.json proc nproc NT NP out.json"""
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
rn, rd, PLAN, PROC, NPROC, NT, NP, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
R2 = Fr(rn, rd)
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


def lens_ok_cell(xc, yc, s_iv, l_iv, th_iv, ph_iv):
    rho = iv.sqrt(l_iv ** 2 - s_iv ** 2)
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


def try_cell(s_lo, s_hi, l_lo, l_hi, t_lo, t_hi, p_lo, p_hi, z0, depth):
    """returns (certified area, witness list, last z)."""
    sc, lc, tc, pc = (s_lo + s_hi) / 2, (l_lo + l_hi) / 2, (t_lo + t_hi) / 2, (p_lo + p_hi) / 2
    rho = np.sqrt(lc ** 2 - sc ** 2)
    n = np.cos(tc) * V0F + np.sin(tc) * (np.cos(pc) * E1F + np.sin(pc) * E2F)
    wf = sc * DF + rho * n
    z = search(wf, z0)
    if z is not None and z[8] > 0:
        sv, tv = rational(z[:4]), rational(z[4:8])
        if exact_checks(sv, tv):
            xc, yc = frame_coords(sv), frame_coords(tv)
            if lens_ok_cell(xc, yc, iv.mpf([s_lo, s_hi]), iv.mpf([l_lo, l_hi]), iv.mpf([t_lo, t_hi]), iv.mpf([p_lo, p_hi])):
                area = (p_hi - p_lo) * (np.cos(t_lo) - np.cos(t_hi))
                return area, [[s_lo, s_hi, l_lo, l_hi, t_lo, t_hi, p_lo, p_hi, [str(v) for v in sv], [str(v) for v in tv]]], z[:8]
    if depth >= 2 or z is None:
        return 0.0, [], z0
    area, wits, zl = 0.0, [], (z[:8] if z is not None else z0)
    tm, pm = (t_lo + t_hi) / 2, (p_lo + p_hi) / 2
    for (a, b_), (c_, d_) in [((t_lo, tm), (p_lo, pm)), ((t_lo, tm), (pm, p_hi)), ((tm, t_hi), (p_lo, pm)), ((tm, t_hi), (pm, p_hi))]:
        a2, w2, zl = try_cell(s_lo, s_hi, l_lo, l_hi, a, b_, c_, d_, zl, depth + 1)
        area += a2
        wits += w2
    return area, wits, zl


plan = json.load(open(PLAN))
assert Fr(plan["r"]) == R2
boxes = plan["boxes"][PROC::NPROC]
t_edges = np.linspace(0, np.radians(85), NT + 1)
p_edges = np.linspace(0, np.pi / 2, NP + 1)
allw, zl = [], None
for (k, j, s_lo, s_hi, l_lo, l_hi, mass) in boxes:
    if s_hi >= l_lo:
        continue
    area = 0.0
    for i in range(NT):
        for jj in range(NP):
            a, w, zl = try_cell(s_lo, s_hi, l_lo, l_hi, float(t_edges[i]), float(t_edges[i + 1]), float(p_edges[jj]), float(p_edges[jj + 1]), zl, 0)
            area += a
            allw += w
    print(f"box k={k} j={j} s=[{s_lo:.5f},{s_hi:.5f}] l=[{l_lo:.4f},{l_hi:.4f}] mass={mass:.4f}: psi_low ~ {area/np.pi:.4f}", flush=True)
    json.dump({"r": str(R2), "witnesses": allw}, open(OUT, "w"))
json.dump({"r": str(R2), "witnesses": allw}, open(OUT, "w"))
print("DONE", flush=True)
