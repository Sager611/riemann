r"""spread2.py - (NUMERICAL, SLSQP multi-start) how far apart can the 'midpoint windows' of two short T-far patch pairs be?
Short pair e = (x, y): |x-y|^2 >= T2, b-angle d_e < DMAX (default 120); midpoint m_e = mean b-direction, half-width w_e = (DMAX - d_e)/2.
Maximise  ang(m_e, m_f) + w_e + w_f  over x, y, x2, y2 in Omega_3(r) with |b| >= beta, all six pairs <= 1.
Optional Q-mode (Q=1): each of the four points also has a same-closed-cell T-far patch partner (4 more points, all 8 pairwise <= 1).
usage: spread2.py r A B [starts] [seed] [Q] [DMAX]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3])
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 100; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
QM = int(sys.argv[6]) if len(sys.argv) > 6 else 0; DMAX = float(sys.argv[7]) if len(sys.argv) > 7 else 120.0
T2 = 0.998001; beta = 0.25; rng = np.random.default_rng(seed); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
NP = 8 if QM else 4
def bang(b1, b2):
    c = (b1 @ b2) / math.sqrt((b1 @ b1) * (b2 @ b2) + 1e-18); return math.degrees(math.acos(max(-1, min(1, c))))
def mid(b1, b2):
    v = b1 / np.linalg.norm(b1) + b2 / np.linalg.norm(b2); return math.degrees(math.atan2(v[1], v[0]))
def score(v):
    Z = v.reshape(NP, 4); x, y, x2, y2 = Z[:4]
    de, df = bang(x[2:], y[2:]), bang(x2[2:], y2[2:])
    me, mf = mid(x[2:], y[2:]), mid(x2[2:], y2[2:])
    dm = abs(me - mf) % 360; dm = min(dm, 360 - dm)
    return dm + (DMAX - de) / 2 + (DMAX - df) / 2, de, df, dm
def cons(v):
    Z = v.reshape(NP, 4); out = []
    for z in Z: out += [r - z @ z, *(1 - ((z[None] - P4) ** 2).sum(1)), z[2:] @ z[2:] - beta ** 2]
    D = ((Z[:, None] - Z[None]) ** 2).sum(-1)
    iu = np.triu_indices(NP, 1); out += list(1 - D[iu])
    out += [D[0, 1] - T2, D[2, 3] - T2]
    # short: b-angle < DMAX  <=>  cos > cos(DMAX)
    cmax = math.cos(math.radians(DMAX))
    for a, b in ((0, 1), (2, 3)):
        ba, bb = Z[a, 2:], Z[b, 2:]; out.append((ba @ bb) - cmax * math.sqrt((ba @ ba) * (bb @ bb) + 1e-18))
    if QM:
        for a in range(4):
            p = a + 4; out.append(D[a, p] - T2)
            ua, up = Z[a, :2], Z[p, :2]
            # same closed cell: cell of a (nearest contact index k) also nearest for p  (k chosen at start, stored in KS)
            k = KS[a]
            out += [((ua - P[j]) ** 2).sum() - ((ua - P[k]) ** 2).sum() for j in range(3) if j != k]
            out += [((up - P[j]) ** 2).sum() - ((up - P[k]) ** 2).sum() for j in range(3) if j != k]
    return np.array(out)
def obj(v):
    Z = v.reshape(NP, 4); x, y, x2, y2 = Z[:4]
    s = 0.0
    # smooth surrogate: maximise angle between midpoint vectors + widths ~ maximise -cos(mid angle) - cos-based widths
    def unit(b): return b / math.sqrt(b @ b + 1e-18)
    me = unit(x[2:]) + unit(y[2:]); mf = unit(x2[2:]) + unit(y2[2:])
    cm = (me @ mf) / math.sqrt((me @ me) * (mf @ mf) + 1e-18)
    return cm - 0.5 * (unit(x[2:]) @ unit(y[2:])) - 0.5 * (unit(x2[2:]) @ unit(y2[2:]))
best = (-1, None)
for t in range(NS):
    KS = [int(k) for k in rng.integers(0, 3, 4)]
    Z0 = []
    for a in range(NP):
        k = KS[a % 4]; th = rng.uniform(0, 2 * np.pi)
        u = P[k] * rng.uniform(0.0, 0.9) + rng.normal(scale=0.08, size=2); s = rng.uniform(beta, R)
        if a >= 4: th = th + np.pi
        Z0.append(np.r_[u, s * math.cos(th), s * math.sin(th)])
    v0 = np.concatenate(Z0)
    o = minimize(obj, v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    if cons(o.x).min() < -1e-9: continue
    sc = score(o.x)
    if sc[0] > best[0]: best = (sc[0], o.x, sc)
sc = best[2]
print(f'r={r} A={A} B={B} Q={QM} DMAX={DMAX} starts={NS}: max (mid-distance + widths) = {best[0]:.2f}  [d_e {sc[1]:.1f}, d_f {sc[2]:.1f}, mid dist {sc[3]:.1f}]' if best[1] is not None else 'none feasible')
if best[1] is not None:
    Z = best[1].reshape(NP, 4)
    for a, z in enumerate(Z):
        print(f'  p{a}: u=({z[0]:+.3f},{z[1]:+.3f}) |u|={np.hypot(z[0], z[1]):.3f} |b|={np.linalg.norm(z[2:]):.3f} phi={math.degrees(math.atan2(z[3], z[2])) % 360:.1f} cell {int(np.argmin(((z[:2]-P)**2).sum(1)))}')
