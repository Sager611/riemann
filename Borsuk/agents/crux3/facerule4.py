#!/usr/bin/env python3
"""facerule4.py (agent crux3): FACE RULE for a four-contact outer body (numerical evaluation, multistart SLSQP).
Special contact q_s; face F = the other three contacts; n = unit vector along q_s - centroid(F) projected to H; rho = <y, n>.
Cells (closed, may overlap):  T = {z + kT*rho >= t0, z >= zs},  B = {z - kB*rho <= b0, z <= zs},  zs = (kT b0 + kB t0)/(kT + kB),
S_j (j in F) = {z + kT*rho <= t0, z - kB*rho >= b0, phi in [phi_j + psi - 120, phi_j + psi]}   (phi = angle around n in H,
phi_j = angle of contact j; the three sectors tile the circle when the face is equilateral; otherwise boundaries at phi_j + psi).
Body: B(0,R) cap_i B(q_i,1) cap {ZB <= z <= ZT}.   Usage: facerule4.py INST.json NS s t0 kT b0 kB psi [opt]"""
import sys, os, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]); sidx = int(sys.argv[3]); par0 = [float(v) for v in sys.argv[4:9]]
ZT = float(os.environ.get('ZT', '0.5')); ZB = float(os.environ.get('ZB', '-9'))
P = np.array(inst['centers']); r = inst['r']; rng = np.random.default_rng(0)
F = [i for i in range(4) if i != sidx]
n = np.cross(P[F[1], :3] - P[F[0], :3], P[F[2], :3] - P[F[0], :3]); n /= np.linalg.norm(n)      # true face normal (in H)
if n @ (P[sidx, :3] - P[F, :3].mean(0)) < 0: n = -n                                              # oriented towards q_s
u1 = P[F[0], :3] - (P[F[0], :3] @ n) * n; u1 /= np.linalg.norm(u1); u2 = np.cross(n, u1)
phis = {j: np.degrees(np.arctan2(P[j, :3] @ u2, P[j, :3] @ u1)) for j in F}
def body(v): return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), v[3] - ZB, ZT - v[3]]
def halfplane(ang):  # unit normal in H of the half-plane boundary at angle ang (deg) around n: returns w with <y,w> >= 0 on the ccw side
    a = np.radians(ang); d = np.cos(a) * u1 + np.sin(a) * u2      # boundary ray direction
    return np.cross(n, d)                                          # rotate by +90 deg around n: ccw side positive
MODE = os.environ.get('MODE', '1')
def cells2(par):
    """MODE 2 (r = 1/3 C3 colouring): three upper sectors U_j = {z - kap*rho >= zeta, phi in sector j} and the lower half split
    by rho: B = {z - kap*rho <= zeta, rho - nu*z >= rho0} (towards q_s), Tp = {z - kap*rho <= zeta, rho - nu*z <= rho0}."""
    zeta, kap, rho0, nu, psi = par
    out = {}
    out['B'] = lambda v: np.r_[zeta - v[3] + kap * (v[:3] @ n), (v[:3] @ n) - nu * v[3] - rho0]
    out['Tp'] = lambda v: np.r_[zeta - v[3] + kap * (v[:3] @ n), rho0 - (v[:3] @ n) + nu * v[3]]
    order = sorted(F, key=lambda j: phis[j] % 360)
    for idx, j in enumerate(order):
        jp = order[idx - 1]
        w_end = halfplane(phis[j] + psi); w_start = halfplane(phis[jp] + psi)
        out['U%d' % j] = (lambda v, ws=w_start, we=w_end: np.r_[v[3] - kap * (v[:3] @ n) - zeta, v[:3] @ ws, -(v[:3] @ we)])
    return out
def cells(par):
    if MODE == '2': return cells2(par)
    t0, kT, b0, kB, psi = par
    zs = (kT * b0 + kB * t0) / (kT + kB)          # the two tilted planes meet at height zs; T, B are cut flat there
    out = {}
    out['T'] = lambda v: np.r_[v[3] + kT * (v[:3] @ n) - t0, v[3] - zs]
    out['B'] = lambda v: np.r_[b0 - v[3] + kB * (v[:3] @ n), zs - v[3]]
    order = sorted(F, key=lambda j: phis[j] % 360)
    for idx, j in enumerate(order):
        jp = order[idx - 1]                                   # previous contact in angular order
        w_end = halfplane(phis[j] + psi); w_start = halfplane(phis[jp] + psi)
        out['S%d' % j] = (lambda v, ws=w_start, we=w_end: np.r_[t0 - v[3] - kT * (v[:3] @ n), v[3] - kB * (v[:3] @ n) - b0, v[:3] @ ws, -(v[:3] @ we)])
    return out
def celldiam(f, ns):
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[body(z[:4]), body(z[4:]), f(z[:4]), f(z[4:])]}]
    best, bz = 0.0, None
    for _ in range(ns):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        if np.min(cons[0]['fun'](res.x)) > -1e-9 and -res.fun > best: best, bz = -res.fun, res.x
    return float(np.sqrt(best)), bz
def cover_check(par, N=20000):
    """fraction of sample points of the body not covered by any cell (should be 0 when the 120-degree sectors tile)"""
    X = rng.normal(size=(N, 4)) * 0.4; X = X[[np.min(body(x)) >= 0 for x in X]]
    cs = cells(par); unc = 0
    for x in X:
        if not any(np.min(f(x)) >= -1e-12 for f in cs.values()): unc += 1
    return unc / max(len(X), 1)
def evaluate(par, ns=NS, verbose=False):
    vals = {}
    for k, f in cells(par).items():
        d, bz = celldiam(f, ns); vals[k] = d
        if verbose and bz is not None: print('   ', k, round(d, 5), np.round(bz[:4], 3).tolist(), np.round(bz[4:], 3).tolist(), flush=True)
    return max(vals.values()), vals
print('r', r, 'special', sidx, 'face', F, 'phis', {k: round(v, 1) for k, v in phis.items()}, 'uncovered frac', cover_check(par0), flush=True)
m, vals = evaluate(par0, verbose=True)
print(json.dumps({'par': par0, 'max': round(m, 5), 'cells': {k: round(v, 5) for k, v in vals.items()}}), flush=True)
if sys.argv[-1] == 'opt':
    res = minimize(lambda p: evaluate(p, ns=max(6, NS // 2))[0], par0, method='Nelder-Mead',
                   options={'maxfev': int(os.environ.get('MAXFEV', '150')), 'xatol': 2e-3, 'fatol': 2e-4, 'initial_simplex': None})
    m, vals = evaluate(res.x, verbose=True)
    print(json.dumps({'opt_par': np.round(res.x, 4).tolist(), 'max': round(m, 5), 'cells': {k: round(v, 5) for k, v in vals.items()},
                      'uncovered': cover_check(res.x)}), flush=True)
