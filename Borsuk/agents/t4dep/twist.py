"""twist.py (agent t4dep): NUMERICAL test of two-layer 'twisted' T4 rules (cap + 4 lower sectors + 4 upper sectors, upper sector i
has colour i, its horizontal normal rotated by psi about an axis). Usage: twist.py q01,..,q23 INIT.npy(PD5 theta 5x5) psi_deg zsplit lamz ITERS OUT.npy [axis]"""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts
from cpd import evaluate, slp
q = [float(v) for v in sys.argv[1].split(',')]; X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r)
th0 = np.load(sys.argv[2]); th0 = th0[:, :5] if th0.shape[1] == 6 else th0
psi = np.radians(float(sys.argv[3])); zs = float(sys.argv[4]); lamz = float(sys.argv[5]); IT = int(sys.argv[6]); OUT = sys.argv[7]
ax = np.array([float(v) for v in sys.argv[8].split(',')]) if len(sys.argv) > 8 else np.array([0, 0, 1.0])
ax = ax / np.linalg.norm(ax); K3 = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
Rot = np.eye(3) + np.sin(psi) * K3 + (1 - np.cos(psi)) * K3 @ K3
top = th0[1:].copy(); top[:, :3] = top[:, :3] @ Rot.T; top[:, 3] += lamz; top[:, 4] -= lamz * zs
th = np.vstack([th0, top]); col = [0, 1, 2, 3, 4, 1, 2, 3, 4]
v0, cm0, _ = evaluate(th, col, cen, r2, A0, b0, starts(24, 7)); print('init', round(v0, 5), np.round(cm0, 5).tolist(), flush=True)
th2, val, cm = slp(th, col, cen, r2, A0, b0, IT, log=True)
print('final', round(val, 6), np.round(cm, 5).tolist(), flush=True); np.save(OUT, np.c_[th2, col])
