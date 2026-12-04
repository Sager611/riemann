r"""fodd.py - (NUMERICAL, SLSQP multi-start) try to realise an F-S-F-S-F 5-cycle of conflicted patch points: x -F- a -S- b -F- c -S- d -F- x
(F: T-far, both b-angles in the half-plane H_alpha or both in H'; S: T-far and same closed cell), plus a same-cell T-far partner x' of x;
all six points in Omega_3(r), |b| >= beta, pairwise <= 1.  Maximises the minimal slack (angular memberships in degrees, distances).
usage: fodd.py r A B [starts] [seed] [RIGID]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3])
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 100; seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
RIG = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
T2 = 0.998001; beta = 0.25; rng = np.random.default_rng(seed); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
NAMES = ['x', 'a', 'b', 'c', 'd', "x'"]
def cellc(z, k):
    u = z[:2]; dk = ((u - P[k]) ** 2).sum(); return [((u - P[j]) ** 2).sum() - dk - RIG for j in range(3) if j != k]
def side(z):   # signed sine of the b-angle w.r.t. alpha = 0 (half-plane [0,180): positive)
    return z[3] / math.sqrt(z[2] ** 2 + z[3] ** 2 + 1e-18)
def run(cells, sides, v0):
    # cells: dict point -> cell for a,b (same) c,d (same) x,x' (same); sides: sign for x,a,d (same) and b,c (same)
    def cons(v):
        Z = v.reshape(6, 4); out = []
        for z in Z: out += [r - z @ z, *(1 - ((z[None] - P4) ** 2).sum(1)), z[2:] @ z[2:] - beta ** 2]
        for i, k in enumerate(cells): out += cellc(Z[i], k)
        D = ((Z[:, None] - Z[None]) ** 2).sum(-1)
        for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5)): out.append(D[i, j] - T2)
        out += list(1 - D[np.triu_indices(6, 1)])
        return np.array(out)
    def slack(v):
        Z = v.reshape(6, 4); s = []
        for i in (0, 1, 4): s.append(sides[0] * side(Z[i]))
        for i in (2, 3): s.append(sides[1] * side(Z[i]))
        return min(s)
    o = minimize(lambda v: -slack(v), v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
    if cons(o.x).min() < -1e-9: return None
    return slack(o.x), o.x
best = (-9, None, None)
for t in range(NS):
    ca, cd, cx = rng.integers(0, 3, 3)
    cells = [cx, ca, ca, cd, cd, cx]; sides = (1.0, rng.choice([1.0, -1.0]))
    Z0 = []
    for i in range(6):
        th = rng.uniform(0, np.pi) if (i in (0, 1, 4) and sides[0] > 0) or (i in (2, 3) and sides[1] > 0) else rng.uniform(np.pi, 2 * np.pi)
        if i == 5: th = rng.uniform(0, 2 * np.pi)
        s = rng.uniform(0.28, R); u = P[cells[i]] * rng.uniform(0.0, 0.8) + rng.normal(scale=0.05, size=2)
        Z0.append(np.r_[u, s * math.cos(th), s * math.sin(th)])
    res = run(cells, sides, np.concatenate(Z0))
    if res and res[0] > best[0]: best = (res[0], res[1], (cells, sides))
print(f'r={r} A={A} B={B} RIGID={RIG} starts={NS}: best min side-slack {best[0]:.4f} ({"REALISED" if best[0] > 0 else "not realised"}) cells/sides {best[2]}')
if best[1] is not None:
    Z = best[1].reshape(6, 4)
    for n, z in zip(NAMES, Z):
        print(f'  {n:2s}: u=({z[0]:+.3f},{z[1]:+.3f}) |u|={np.hypot(z[0],z[1]):.3f} |b|={np.linalg.norm(z[2:]):.3f} phi={math.degrees(math.atan2(z[3], z[2])) % 360:7.2f} cell {int(np.argmin(((z[:2]-P)**2).sum(1)))}')
