r"""cross4.py - (NUMERICAL, SLSQP multi-start) minimal b-angle of a CROSS-cell T-far pair (x, y) of CONFLICTED patch points:
x has a same-closed-cell T-far patch partner x', y has y'; all four points in Omega_3(r) with |b| >= beta, pairwise <= 1.
Also (mode same) the minimal b-angle of a same-cell T-far patch pair.  usage: cross4.py r A B [starts] [seed] [T2] [beta]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3])
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 200; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
T2 = float(sys.argv[6]) if len(sys.argv) > 6 else 0.998001; beta = float(sys.argv[7]) if len(sys.argv) > 7 else 0.25
rng = np.random.default_rng(seed); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]
P4 = np.c_[P, np.zeros((3, 2))]
import os
RIG = float(os.environ.get('RIGID', '0'))
RHO = float(os.environ.get('RHO', '0'))     # partners x', y' (and x, y if RHOALL) must have |u| >= RHO
RHOALL = int(os.environ.get('RHOALL', '0'))   # require |u-p_j|^2 - |u-p_k|^2 >= RIG (outside the RIG-thickening of the other cells)
def cellcons(z, k):   # z (4,) in closed cell k: |u-p_k|^2 <= |u-p_j|^2 (- RIG)
    u = z[:2]; dk = ((u - P[k]) ** 2).sum()
    return np.array([((u - P[j]) ** 2).sum() - dk - RIG for j in range(3) if j != k])
def notcell(z, k, eps=1e-7):  # z strictly outside closed cell k: some j with |u-p_j|^2 < |u-p_k|^2  -> enforce via the cell of z
    return None
def omega(z):
    return np.r_[r - z @ z, 1 - ((z[None] - P4) ** 2).sum(1), z[2:] @ z[2:] - beta ** 2]
def run(c, cp, z0):
    def unpack(v): return v[0:4], v[4:8], v[8:12], v[12:16]
    def obj(v):
        x, y, _, _ = unpack(v); bx, by = x[2:], y[2:]
        return -(bx @ by) / math.sqrt((bx @ bx) * (by @ by) + 1e-18)
    def cons(v):
        x, y, xp, yp = unpack(v); out = []
        for z in (x, y, xp, yp): out.append(omega(z))
        out.append(cellcons(x, c)); out.append(cellcons(xp, c)); out.append(cellcons(y, cp)); out.append(cellcons(yp, cp))
        # x not in cell cp and y not in cell c (cross): enforce strict separation from the other's cell by margin
        u = x[:2]; out.append(np.array([((u - P[cp]) ** 2).sum() - ((u - P[c]) ** 2).sum() - 1e-6]))
        u = y[:2]; out.append(np.array([((u - P[c]) ** 2).sum() - ((u - P[cp]) ** 2).sum() - 1e-6]))
        d = lambda a, b: ((a - b) ** 2).sum()
        out.append(np.array([d(x, y) - T2, d(x, xp) - T2, d(y, yp) - T2]))
        out.append(np.array([1 - d(x, y), 1 - d(x, xp), 1 - d(y, yp), 1 - d(x, yp), 1 - d(y, xp), 1 - d(xp, yp)]))
        if RHO > 0:
            out.append(np.array([xp[:2] @ xp[:2] - RHO ** 2, yp[:2] @ yp[:2] - RHO ** 2]))
            if RHOALL: out.append(np.array([x[:2] @ x[:2] - RHO ** 2, y[:2] @ y[:2] - RHO ** 2]))
        return np.concatenate(out)
    o = minimize(obj, z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 600, 'ftol': 1e-13})
    ok = cons(o.x).min() >= -1e-9
    return ok, -o.fun, o.x
def rand_pt(k, side=1):
    # random point near cell k with large-ish b
    for _ in range(1000):
        u = rng.uniform(-R, R, 2); b = rng.normal(size=2); b /= np.linalg.norm(b); s = rng.uniform(beta, R)
        z = np.r_[u, s * b]
        if omega(z).min() >= 0 and cellcons(z, k).min() >= 0: return z
    return np.r_[P[k] * 0.5, 0.3, 0.0]
best = {}
for c, cp in [(0, 1), (1, 2), (0, 2)]:
    bv, bz = -2, None
    for t in range(NS):
        x = rand_pt(c); y = rand_pt(cp); xp = rand_pt(c); yp = rand_pt(cp)
        th = rng.uniform(0, 2 * np.pi)
        ok, v, z = run(c, cp, np.r_[x, y, xp, yp])
        if ok and v > bv: bv, bz = v, z
    best[(c, cp)] = (bv, bz)
    ang_ = math.degrees(math.acos(max(-1, min(1, bv)))) if bz is not None else float('nan')
    msg = f'cells {c}-{cp}: min cross b-angle {ang_:.3f} deg'
    if bz is not None:
        x, y, xp, yp = bz[:4], bz[4:8], bz[8:12], bz[12:16]
        f = lambda z: f'u=({z[0]:+.3f},{z[1]:+.3f}) |b|={np.linalg.norm(z[2:]):.3f} phi={math.degrees(math.atan2(z[3], z[2])) % 360:.1f}'
        msg += f'\n   x {f(x)}\n   y {f(y)}\n   x\' {f(xp)}\n   y\' {f(yp)}'
    print(msg, flush=True)
print(f'r={r} A={A} B={B} T2={T2} beta={beta} starts={NS}')
