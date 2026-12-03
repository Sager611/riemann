"""ple4obs.py (agent sep4): the 10-point PLE4 obstruction (two adjacent cap points y-, y+ in opposite caps, each with slab 'killers' in
all four cells at distance >= T) at regular configurations of radius^2 r: maximise the minimal slack s of the far conditions
(|y- - y+|^2, |y - z|^2 >= T^2 + s) and of the cell margins, subject to: all points in Omega4, pairwise <= 1, killers in the slab
|t| <= beta0 + 1e-4, y-/y+ in the caps.  s > 0 => PLE4 (nearest-contact slab) fails at that configuration (numerical witness; exactify with
exact_ple4cex.py-style rounding).  Starts: the r = 0.32 witness scaled, plus random.  Usage: ple4obs.py T NSTART r1 r2 ..."""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); NST = int(sys.argv[2]); RS = [float(x) for x in sys.argv[3:]]
HERE = os.path.dirname(os.path.abspath(__file__))
W = np.load(os.path.join(HERE, 'aws', 'pleadv_reg_0.3200_cex.npy'))
# witness indices: y- = 15, killers 8 (cell 3), 9 (cell 0), 12 (cell 2), 13 (cell 1); y+ = 17, killers 7 (0), 14 (2), 16 (3), 18 (1)
IDX = [15, 17, 9, 13, 12, 8, 7, 18, 14, 16]          # y-, y+, killers of y- in cells 0,1,2,3, killers of y+ in cells 0,1,2,3
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
rng = np.random.default_rng(3)
for r in RS:
    P = np.hstack([V * np.sqrt(r), np.zeros((4, 1))]); N = np.array([0, 0, 0, 1.0]); beta = np.sqrt(r - T * T / 4) + 1e-4
    def unpack(w):
        return w[:40].reshape(10, 4), w[40]
    def cons(w):
        Z, s = unpack(w); out = []
        for z in Z:
            out += [r - 1e-7 - z @ z] + list(1 - ((z - P) ** 2).sum(1))
        for i in range(10):
            for j in range(i):
                out.append(1 - ((Z[i] - Z[j]) ** 2).sum())
        ym, yp = Z[0], Z[1]
        out += [-(ym @ N) - beta - 1e-6, (yp @ N) - beta - 1e-6, ((ym - yp) ** 2).sum() - T * T - s]
        for k in range(4):
            zm, zp = Z[2 + k], Z[6 + k]
            for z, y in ((zm, ym), (zp, yp)):
                out += [beta - (z @ N), beta + (z @ N), ((y - z) ** 2).sum() - T * T - s]
                out += [z @ P[k] - z @ P[b] - s * 0.1 for b in range(4) if b != k]
        return np.array(out)
    best = -1.0; bw = None
    base = W[IDX] * np.sqrt(r / 0.32)
    for st in range(NST):
        Z0 = base + (rng.normal(size=base.shape) * 0.02 if st else 0)
        w0 = np.r_[Z0.ravel(), 0.0]
        res = minimize(lambda w: -w[40], w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 2000, 'ftol': 1e-14})
        if cons(res.x).min() >= -1e-9 and res.x[40] > best:
            best = float(res.x[40]); bw = res.x
    print(json.dumps({'r': r, 'beta': round(float(beta), 5), 'max_slack': best, 'PLE4_obstruction': bool(best > 0),
                      'depths': None if bw is None else [round(float(z @ N), 4) for z in unpack(bw)[0][:2]]}), flush=True)
    if bw is not None and best > 0:
        np.save(os.path.join(HERE, 'out', 'ple4obs_r%.4f.npy' % r), np.vstack([P, unpack(bw)[0]]))
