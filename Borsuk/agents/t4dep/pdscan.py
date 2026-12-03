"""pdscan.py (agent t4dep): NUMERICAL multistart of pdopt's SLP at one configuration.
Usage: pdscan.py q01,..,q23 NPERT ITERS OUT.json [Clist] [lamlist] [noise]"""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts
from pdopt import evaluate, slp, init_t4
q = [float(v) for v in sys.argv[1].split(',')]; NP = int(sys.argv[2]); IT = int(sys.argv[3]); OUT = sys.argv[4]
Cs = [float(v) for v in sys.argv[5].split(',')] if len(sys.argv) > 5 else [-0.2, -0.24]
lams = [float(v) for v in sys.argv[6].split(',')] if len(sys.argv) > 6 else [3.0, 10.0]
noise = float(sys.argv[7]) if len(sys.argv) > 7 else 0.1
X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r); rng = np.random.default_rng(5)
print(json.dumps({'q': q, 'r': round(r, 6), 'lam': np.round(lw, 4).tolist()}), flush=True)
best = (9, None, None); res = []
for C in Cs:
    for lam in lams:
        for p in range(NP + 1):
            th = init_t4(X, C, lam)
            if p > 0: th = th + noise * rng.normal(size=th.shape) * np.maximum(np.linalg.norm(th[:, :4], axis=1), 0.3)[:, None]
            t0 = time.time(); th2, val, cm = slp(th, cen, r2, A0, b0, IT, log=False)
            res.append({'C': C, 'lam': lam, 'p': p, 'val': round(val, 6), 'cells': np.round(cm, 5).tolist(), 't': round(time.time() - t0, 1)})
            print(json.dumps(res[-1]), flush=True)
            if val < best[0]: best = (val, th2, res[-1])
print('BEST', best[0], json.dumps(best[2]))
json.dump({'q': q, 'r': r, 'best': best[0], 'theta': best[1].tolist(), 'runs': res}, open(OUT, 'w'))
