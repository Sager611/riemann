import sys, numpy as np, time
sys.path.insert(0, 'Borsuk/agents/dr5')
from coverlib import *
for w in [1/64, 1/128, 1/256]:
    lam = np.array([0.142, 0.142, 0.2331, 0.2331, 0.2507]); lo = np.floor(lam / w) * w; hi = lo + w
    lo[4] = max(1 - hi[:4].sum(), lo[3]); hi[4] = min(1 - lo[:4].sum(), 0.25)
    R = Relax(lo, hi); t0 = time.time(); rng = []
    for k in range(10):
        c = np.zeros(NV); c[k] = 1; mx, _ = R.lpmax(c); c[k] = -1; mn, _ = R.lpmax(c)
        rng.append((round(-mn, 3) if mn is not None else None, round(mx, 3) if mx is not None else None))
    print('w', w, 'box', lo.round(4), hi.round(4), 'ranges', rng, 'ncuts', len(R.bub), 't', round(time.time() - t0, 2))

