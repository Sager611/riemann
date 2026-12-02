"""Pilot step 2: margin of the polytope method on one sorted lambda-box (agent dr5; numerical).
Usage: pilot_box.py NBITS l0 l1 l2 l3 BETA KAPPA NDIR SEED [CELLS]"""
import sys, time, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from boxlib import *
from boxcount_lib import polytope_box
a = sys.argv; NB = int(a[1]); lam = np.array([float(v) for v in a[2:6]]); BETA = float(a[6]); KAP = float(a[7]); ND = int(a[8]); SEED = int(a[9])
CELLS = [int(c) for c in a[10].split(',')] if len(a) > 10 else [0, 1, 2, 3, 4]
w = 2.0 ** -NB
lo = np.floor(lam / w) * w; hi = lo + w
lo = np.maximum(lo, 183/2000); hi = np.minimum(hi, 0.25)
lo4 = max(1 - hi.sum(), lo[3], 183/2000); hi4 = min(1 - lo.sum(), 0.25)
LO = np.r_[lo, lo4]; HI = np.r_[hi, hi4]
A, b, bnds = polytope_box(LO, HI)
P = Poly(A, b, bnds); t0 = time.time(); ok = P.tighten() and tighten_psd(P)
print(json.dumps({'box_lo': LO.round(5).tolist(), 'box_hi': HI.round(5).tolist(), 'feasible': ok, 'ylo': P.ylo.round(4).tolist(), 'yhi': P.yhi.round(4).tolist(), 't_tighten': round(time.time() - t0, 2)}), flush=True)
if not ok: sys.exit()
# Chebyshev centre
A, b, bnds = P.A, P.b, P.bounds; nA = np.linalg.norm(A, axis=1)
res = linprog(np.r_[np.zeros(11), -1], A_ub=np.c_[A, nA], b_ub=b, bounds=bnds + [(0, None)], method='highs')
yc = res.x[:11]; print('cheb radius', res.x[11], 'yc', yc.round(4).tolist(), flush=True)
# weight rule: powd:BETA + KAPPA on the two lightest (indices 0, 1 in sorted order)
W0 = np.zeros(5); W0[0] = W0[1] = KAP; Wm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Wm[p, k] = BETA; Wm[q, k] = BETA
rng = np.random.default_rng(SEED)
for i in CELLS:
    F = Frame(i, W0, Wm); E, eps, c = F.at(yc)
    L = np.linalg.cholesky(E); vals = []; t0 = time.time(); nY = []
    for t in range(ND):
        u = rng.normal(size=4); x = np.linalg.solve(L.T, u / np.linalg.norm(u))   # |x|_E = 1
        v, z, Ys = corner_check2(F, P, x, x, [yc])
        vals.append(v); nY.append(len(Ys))
    vals = np.array(vals)
    print(json.dumps({'cell': i, 'max': round(float(vals.max()), 5), 'q90': round(float(np.quantile(vals, .9)), 5), 'med': round(float(np.median(vals)), 5),
                      'nfail': int(np.sum(vals >= 0)), 'meanY': float(np.mean(nY)), 't_per_dir': round((time.time() - t0) / ND, 3)}), flush=True)

