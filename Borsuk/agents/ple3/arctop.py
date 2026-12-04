r"""arctop.py - (NUMERICAL, SLSQP) adversary for the canonical rule ARC_top = ARC(alpha = b-angle of the patch point m with max |b|):
search a configuration m, x, y, x', y' (all patch points of Omega_3(r), pairwise <= 1, |b_z| <= |b_m|), x ~ y cross-cell T-far with
both b-angles in A_3 = [60, 180) (relative to phi_m = 0) [mode 3] or A_4 = [180, 300) [mode 4]; x' same closed cell as x and T-far from x,
y' likewise.  Maximises the min slack of the arc memberships (deg).  usage: arctop.py r A B MODE [starts] [seed] [RIGID]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3]); MODE = int(sys.argv[4])
NS = int(sys.argv[5]) if len(sys.argv) > 5 else 100; seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
RIG = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
T2 = 0.998001; beta = 0.25; rng = np.random.default_rng(seed); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
LO, HI = (60.0, 180.0) if MODE == 3 else (180.0, 300.0)
def cellc(z, k, rig=0.0):
    u = z[:2]; dk = ((u - P[k]) ** 2).sum(); return [((u - P[j]) ** 2).sum() - dk - rig for j in range(3) if j != k]
def deg(b): return math.degrees(math.atan2(b[1], b[0])) % 360
def unpack(v):
    m = np.r_[v[0], v[1], v[2], 0.0]; return m, v[3:7], v[7:11], v[11:15], v[15:19]
def run(c, cp, v0):
    def cons(v):
        m, x, y, xp, yp = unpack(v); Z = np.array([m, x, y, xp, yp]); out = []
        for z in Z: out += [r - z @ z, *(1 - ((z[None] - P4) ** 2).sum(1)), z[2:] @ z[2:] - beta ** 2]
        for z in (x, y, xp, yp): out.append(m[2] ** 2 - z[2:] @ z[2:])
        out.append(m[2])
        out += cellc(x, c) + cellc(xp, c, RIG) + cellc(y, cp) + cellc(yp, cp, RIG)
        u = x[:2]; out.append(((u - P[cp]) ** 2).sum() - ((u - P[c]) ** 2).sum() - 1e-6)
        u = y[:2]; out.append(((u - P[c]) ** 2).sum() - ((u - P[cp]) ** 2).sum() - 1e-6)
        D = ((Z[:, None] - Z[None]) ** 2).sum(-1)
        out += [D[1, 2] - T2, D[1, 3] - T2, D[2, 4] - T2]
        out += list(1 - D[np.triu_indices(5, 1)])
        return np.array(out)
    def slack(v):
        m, x, y, xp, yp = unpack(v); s = []
        for z in (x, y):
            t = deg(z[2:]); s += [t - LO, HI - t]
        return min(s)
    o = minimize(lambda v: -slack(v), v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
    if cons(o.x).min() < -1e-9: return None
    return slack(o.x), o.x
best = (-1e9, None, None)
for t in range(NS):
    c, cp = rng.choice(3, size=2, replace=False)
    def pt(k, a, s):
        th = math.radians(a); u = P[k] * rng.uniform(0.0, 0.9) + rng.normal(scale=0.05, size=2); return np.r_[u, s * math.cos(th), s * math.sin(th)]
    sm = rng.uniform(0.45, R)
    v0 = np.r_[rng.normal(scale=0.05, size=2), sm, pt(c, rng.uniform(LO, HI), rng.uniform(0.25, 0.45)), pt(cp, rng.uniform(LO, HI), rng.uniform(0.25, 0.45)),
               pt(c, rng.uniform(0, 360), rng.uniform(0.3, 0.5)), pt(cp, rng.uniform(0, 360), rng.uniform(0.3, 0.5))]
    res = run(c, cp, v0)
    if res and res[0] > best[0]: best = (res[0], res[1], (c, cp))
print(f'r={r} A={A} B={B} MODE A_{MODE} RIGID={RIG} starts={NS}: best min slack {best[0]:.3f} deg -> ARC_top {"FAILS" if best[0] > 0 else "not broken"} {best[2]}')
if best[1] is not None:
    for n, z in zip(('m', 'x', 'y', "x'", "y'"), unpack(best[1])):
        print(f'  {n:2s}: u=({z[0]:+.3f},{z[1]:+.3f}) |u|={np.hypot(z[0],z[1]):.3f} |b|={np.linalg.norm(z[2:]):.3f} phi={deg(z[2:]):7.2f} cell {int(np.argmin(((z[:2]-P)**2).sum(1)))}')
