"""Pilot: LP-method margins on a slice relaxation (agent dr5; numerical).  Usage: pilot_slice.py SLICE.pkl BETA KAPPA ALPHA CIRC NDIR SEED CELLS
Rule W_a = BETA*D_a(s) + KAPPA*[a in {0,1}] + ALPHA*lam_a (sorted labelling)."""
import sys, time, json, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicecert import *
a = sys.argv; d = pickle.load(open(a[1], 'rb')); BETA, KAP, ALPHA = float(a[2]), float(a[3]), float(a[4]); CIRC = a[5] == '1'
ND, SEED = int(a[6]), int(a[7]); CELLS = [int(c) for c in a[8].split(',')]
if not d['ok']: print('slice infeasible'); sys.exit()
S = Slice(np.zeros(10), np.ones(10)); S.lo, S.hi, S.cuts = d['lo'].copy(), d['hi'].copy(), list(d['cuts'])
LP = SliceLP(S); rng = np.random.default_rng(SEED)
pts = []
for t in range(6):
    c = np.zeros(NV); c[:16] = rng.normal(size=16); v, y = S.lpmax(c)
    if y is not None: pts.append(y)
yc = np.mean(pts, 0)
W0 = np.zeros(5); W0[0] = W0[1] = KAP; Wm = np.zeros((5, NV))
for k, (p, q) in enumerate(PR): Wm[p, k] = BETA; Wm[q, k] = BETA
for p in range(5): Wm[p, 11 + p] += ALPHA
out = {'slice': d['slice'], 'rule': [BETA, KAP, ALPHA, CIRC]}
for i in CELLS:
    F = Frame(i, W0, Wm, CIRC); E, eps, c, r = F.at(yc); L = np.linalg.cholesky(E); vals = []; t0 = time.time()
    for t in range(ND):
        u = rng.normal(size=4); x = np.linalg.solve(L.T, u / np.linalg.norm(u))
        v, z, Ys = corner_check(F, LP, x, x, [yc])
        vals.append(v)
    vals = np.array(vals)
    out['cell%d' % i] = [round(float(vals.max()), 4), round(float(np.quantile(vals, .9)), 4), int(np.sum(vals >= 0)), round((time.time() - t0) / ND, 3)]
print(json.dumps(out), flush=True)

