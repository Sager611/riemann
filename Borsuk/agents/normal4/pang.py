# pang.py S.npy EM_DEG : (approximately exact) margin of the FIXED-rule graph G_eps (SINGULAR.md s8) on a point set S of Omega_3:
# pairs flagged by lensconf_p at PEPS = EM (sound superset), then theta = min angle(u, -w), u in L_z(y), w in L_y(z), by SLSQP (2 starts);
# margin = largest eps with {theta < eps} 5-colourable (contacts pre-coloured). FRAME env as in fixed_test.
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, os, json, subprocess, time
from scipy.optimize import minimize, nnls
from pysat.solvers import Cadical153
os.environ.setdefault('LENSCONF', os.path.join(os.path.dirname(os.path.abspath(__file__)), (_paths_os.environ.get('RIEMANN_PATH_A02216B963', 'input-a02216b963'))))
import fixed_test as ft
S = np.load(sys.argv[1]); n = len(S); EM = float(sys.argv[2]); t0 = time.time()
r = 1/3; R = np.sqrt(r); C = ft.PB
fn = (_paths_os.path.join(_paths_tmp(), 'pang_%d.pts')) % os.getpid(); fe = (_paths_os.path.join(_paths_tmp(), 'pang_%d.edges')) % os.getpid()
ft.write_pts(fn, S); env = dict(os.environ); env['PEPS'] = str(EM)
subprocess.run([ft.BIN, 'pairs', fn, fe], check=True, env=env, stderr=subprocess.DEVNULL)
E = np.fromfile(fe, sep=' ').reshape(-1, 4)[:, :2].astype(int)
if os.environ.get('PBAND'):
    dd = np.linalg.norm(S[E[:, 0]] - S[E[:, 1]], axis=1); E = E[dd >= 1 - 2 * np.sin(np.radians(EM) / 2) - 1e-9]
def rows(y, z):
    D = y[None] - C; d = y - z
    return np.vstack([y[None], D, d[None]]), np.r_[(y @ y + 1 - r) / 2, (D * D).sum(1) / 2, d @ d / 2]
def ldp_pt(A, b):
    Em = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(Em, f, maxiter=50 * Em.shape[1]); rr = Em @ lam - f
    if np.linalg.norm(rr) < 1e-13 or abs(rr[4]) < 1e-15: return None
    u = -rr[:4] / rr[4]; return u / np.linalg.norm(u) if np.linalg.norm(u) <= 1 + 1e-9 else None
ang = []
for (i, j) in E:
    A1, b1 = rows(S[i], S[j]); A2, b2 = rows(S[j], S[i])
    p1 = ldp_pt(A1, b1); p2 = ldp_pt(A2, b2)
    if p1 is None or p2 is None: ang.append(np.inf); continue
    cons = [{'type': 'ineq', 'fun': lambda z: A1 @ z[:4] - b1, 'jac': lambda z: np.hstack([A1, np.zeros((len(A1), 4))])},
            {'type': 'ineq', 'fun': lambda z: A2 @ z[4:] - b2, 'jac': lambda z: np.hstack([np.zeros((len(A2), 4)), A2])},
            {'type': 'eq', 'fun': lambda z: np.array([z[:4] @ z[:4] - 1, z[4:] @ z[4:] - 1]),
             'jac': lambda z: np.array([np.r_[2 * z[:4], np.zeros(4)], np.r_[np.zeros(4), 2 * z[4:]]])}]
    best = np.inf
    d = S[i] - S[j]; d /= np.linalg.norm(d)
    for z0 in (np.r_[p1, p2], np.r_[d, -d]):
        o = minimize(lambda z: z[:4] @ z[4:], z0, jac=lambda z: np.r_[z[4:], z[:4]], constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-14})
        u, w = o.x[:4], o.x[4:]
        if abs(u @ u - 1) < 1e-8 and abs(w @ w - 1) < 1e-8 and (A1 @ u - b1).min() > -1e-10 and (A2 @ w - b2).min() > -1e-10:
            best = min(best, np.degrees(np.arccos(np.clip(-(u @ w), -1, 1))))
    ang.append(best)
ang = np.array(ang)
def sat(eps):
    Sv = Cadical153()
    for k in range(n): Sv.add_clause([int(5 * k + c + 1) for c in range(5)])
    for (i, j), a in zip(E, ang):
        if a < eps:
            for c in range(5): Sv.add_clause([int(-(5 * i + c + 1)), int(-(5 * j + c + 1))])
    for k in range(3): Sv.add_clause([5 * k + k + 1])
    ok = Sv.solve(); Sv.delete(); return ok
lo, hi = 0.0, EM
if sat(EM): lo = EM; hi = None
else:
    for _ in range(14):
        mid = (lo + hi) / 2
        if sat(mid): lo = mid
        else: hi = mid
np.save(os.environ.get('OUT', (_paths_os.path.join(_paths_tmp(), 'pang'))) + '_ang.npy', np.c_[E, ang])
print(json.dumps({'set': sys.argv[1], 'n': n, 'flagged': int(len(E)), 'exact0': int((ang < 1e-6).sum()), 'below1': int((ang < 1).sum()),
                  'below2': int((ang < 2).sum()), 'margin_deg': round(lo, 4), 'unsat_at': (round(hi, 4) if hi else None), 'sec': round(time.time() - t0, 1)}))
