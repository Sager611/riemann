"""Falsifier for T4h (the certificate relaxation of the light-contact / close-pair reduction; agent p7cert).
Four contacts q_a in H = R^3 x {0} on the sphere |q_a|^2 = rho (circumcentre o' = 0 of the four, ANY tetrahedron), pairwise <= 1,
total defect sum_{a<b}(1 - |q_a - q_b|^2) <= DB.  Centre o = (0, h), h in [HLO, HHI]; r = rho + h^2.  Frame n = e4: <x - o, n> <= 1/2.
Body: B(o, sqrt r) cap B((q_a, 0), 1).  Rule: cap {z - h <= C(h)}, cylinders {z - h >= C(h)} cap Voronoi(q_1 | q_2, q_3, q_4);
C(h) = C0 + KAP*h.  Maximise |x - y| over x, y in one part.  Numerical.
Usage: t4h_adv.py DB HLO HHI C0 KAP PART NSTART SEED   (PART 0 = cap, 1 = cylinder)"""
import sys, json, numpy as np
from scipy.optimize import minimize
DB, HLO, HHI, C0, KAP, PART, NS, seed = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
rng = np.random.default_rng(seed); iu = np.triu_indices(4, 1)
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)   # |T0_a| = 1, edges sqrt(8/3)
def unpack(z): return z[:12].reshape(4, 3), z[12], z[13], z[14:18], z[18:22]       # Q, rho, h, x, y
def eqf(z):
    Q, rho, h, x, y = unpack(z); return np.sum(Q**2, 1) - rho
def ineqf(z):
    Q, rho, h, x, y = unpack(z); P = np.c_[Q, np.zeros(4)]; o = np.r_[0, 0, 0, h]; C = C0 + KAP * h
    d2 = np.sum((Q[:, None] - Q[None])**2, 2)[iu]
    out = [1 - d2, [DB - np.sum(1 - d2), h - HLO, HHI - h, rho - 0.2]]
    for v in (x, y):
        out += [[rho + h*h - (v - o) @ (v - o)], 1 - np.sum((P - v)**2, 1), [0.5 - (v[3] - h)]]
        if PART == 0: out += [[C - (v[3] - h)]]
        else: out += [[(v[3] - h) - C], [(Q[0] - Q[j]) @ v[:3] for j in (1, 2, 3)]]
    return np.concatenate([np.atleast_1d(np.asarray(o_, float)) for o_ in out])
cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
def start():
    for _ in range(20000):
        Rr, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        Q = T0 + rng.uniform(0, 0.12) * rng.normal(size=(4, 3)); Q /= np.linalg.norm(Q, axis=1)[:, None]
        sc = np.sqrt(3 / 8) * rng.uniform(0.97, 1.0); Q = sc * Q @ Rr.T
        d2 = np.sum((Q[:, None] - Q[None])**2, 2)[iu]
        if d2.max() > 1 or np.sum(1 - d2) > DB: continue
        rho = sc * sc; h = rng.uniform(HLO, HHI); o = np.r_[0, 0, 0, h]; C = C0 + KAP * h; P = np.c_[Q, np.zeros(4)]
        V = o + rng.uniform(-1, 1, (6000, 4)) * np.sqrt(rho + h * h)
        ok = (np.sum((V - o)**2, 1) <= rho + h*h) & np.all(np.sum((V[:, None] - P[None])**2, 2) <= 1, 1) & (V[:, 3] - h <= 0.5)
        if PART == 0: ok &= V[:, 3] - h <= C
        else: ok &= (V[:, 3] - h >= C) & np.all((V[:, :3] @ (Q[0] - Q[1:]).T) >= 0, 1)
        idx = np.flatnonzero(ok)
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        return np.r_[Q.ravel(), rho, h, V[i], V[j]]
    raise RuntimeError('no start')
best = (-1, None)
for st in range(NS):
    try: z0 = start()
    except RuntimeError: continue
    res = minimize(lambda z: -np.sum((unpack(z)[3] - unpack(z)[4])**2), z0, constraints=cons, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
    z = res.x
    try: viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    except Exception: continue
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
if best[1] is None: print(json.dumps({'DB': DB, 'h': [HLO, HHI], 'C0': C0, 'kap': KAP, 'part': PART, 'best': None})); sys.exit()
Q, rho, h, x, y = unpack(best[1]); d2 = np.sum((Q[:, None] - Q[None])**2, 2)[iu]
print(json.dumps({'DB': DB, 'h': [HLO, HHI], 'C0': C0, 'kap': KAP, 'part': PART, 'best': round(float(best[0]), 5), 'h_at': round(float(h), 4),
                  'rho': round(float(rho), 4), 'defect': round(float(np.sum(1 - d2)), 4), 'edges': [round(float(np.sqrt(v)), 4) for v in d2]}))
