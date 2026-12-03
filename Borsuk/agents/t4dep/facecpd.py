"""facecpd.py (agent t4dep): NUMERICAL test of C3 'face' coloured power diagrams (crux3 m4_structure §B) on a four-contact body:
distinguished contact s; colour 0 = top pieces {z high} u {towards q_s, z > zs}; colour 1 = bottom pieces; colours 2-4 = three sectors
around the axis q_s (rotated by psi). SLP minimax over all 7 sites (cpd.py).  Usage: facecpd.py q01,..,q23 s NRUN ITERS OUT.jsonl [seed]"""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts
from cpd import evaluate, slp
q = [float(v) for v in sys.argv[1].split(',')]; sidx = int(sys.argv[2]); NR = int(sys.argv[3]); IT = int(sys.argv[4]); OUT = sys.argv[5]
rng = np.random.default_rng(int(sys.argv[6]) if len(sys.argv) > 6 else 0)
X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r)
F = [i for i in range(4) if i != sidx]
ns = X[sidx] / np.linalg.norm(X[sidx])
def init():
    psi = np.radians(rng.uniform(-30, 30)); lam = rng.uniform(2, 5); kap = rng.uniform(1, 5); mu = rng.uniform(0.5, 3); gam = rng.uniform(0.5, 2)
    zt = rng.uniform(0.3, 0.45); zb = rng.uniform(-0.55, -0.4); zs = rng.uniform(-0.1, 0.1); rho0 = rng.uniform(-0.1, 0.25)
    th = []; col = []
    th.append(np.r_[0, 0, 0, lam, -lam * zt]); col.append(0)                     # T1
    th.append(np.r_[kap * ns, mu, -kap * rho0 - mu * zs]); col.append(0)        # T2
    th.append(np.r_[0, 0, 0, -lam, lam * zb]); col.append(1)                     # B1
    th.append(np.r_[kap * ns, -mu, -kap * rho0 + mu * zs]); col.append(1)       # B2
    K3 = np.array([[0, -ns[2], ns[1]], [ns[2], 0, -ns[0]], [-ns[1], ns[0], 0]]); Rot = np.eye(3) + np.sin(psi) * K3 + (1 - np.cos(psi)) * K3 @ K3
    for c, j in enumerate(F):
        u = X[j] - (X[j] @ ns) * ns; u /= np.linalg.norm(u); u = Rot @ u
        th.append(np.r_[gam * u, 0, 0]); col.append(2 + c)
    return np.array(th), col
with open(OUT, 'a') as f:
    for run in range(NR):
        th, col = init(); t0 = time.time()
        v0, cm0, _ = evaluate(th, col, cen, r2, A0, b0, starts(24, 7))
        th2, val, cm = slp(th, col, cen, r2, A0, b0, IT, log=False)
        rec = {'q': q, 'r': r, 's': sidx, 'init': v0, 'val': val, 'cells': cm, 'theta': th2.tolist(), 'col': col, 't': time.time() - t0}
        f.write(json.dumps(rec) + '\n'); f.flush(); print(run, round(v0, 4), '->', round(val, 5), np.round(cm, 4).tolist(), round(time.time() - t0, 1), flush=True)
