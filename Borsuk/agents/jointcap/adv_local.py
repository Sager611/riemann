"""adv_local.py (NUMERICAL): (1+1)-ES started from a given polynomial shape (Re z1^3 + Re z2^3 by default), maximizing the forced
first-order event 15 E[psi_r] (adv_poly.score). Usage: python adv_local.py r iters seed"""
import sys
import json
import numpy as np
r, ITERS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
sys.argv = ['adv_poly.py', r, '0', str(SEED)]
import adv_poly as AP

idx = {e: b for b, e in enumerate(AP.EXPS)}
c = np.zeros(AP.NB)
for e, v in [((3, 0, 0, 0), 1), ((1, 2, 0, 0), -3), ((0, 0, 3, 0), 1), ((0, 0, 1, 2), -3)]:
    c[idx[e]] += v
x = np.concatenate([[0, 0, 0, 0, 1.0], c])
rng = np.random.default_rng(SEED)
v, a = AP.score(x)
print(f"start {v:.4f} amp {a:.4f}", flush=True)
step = 0.2
for it in range(ITERS):
    x2 = x.copy()
    mask = rng.random(len(x)) < 0.2
    x2[:4] += 0.02 * step * rng.normal(size=4) * mask[:4]
    x2[4] = min(1.0, abs(x2[4] + 0.05 * step * rng.normal() * mask[4]))
    x2[5:] += step * rng.normal(size=AP.NB) * mask[5:]
    v2, a2 = AP.score(x2)
    if v2 >= v:
        x, v, a = x2, v2, a2
        step *= 1.2
    else:
        step *= 0.95
    step = min(max(step, 1e-3), 2.0)
    if it % 200 == 0:
        print(f"it {it}: {v:.4f} amp {a:.4f} step {step:.3f}", flush=True)
        json.dump({"r": r, "exps": AP.EXPS, "x": [float(t) for t in x], "val": float(v)}, open(f"advlocal_{r}_{SEED}.json", "w"))
print(f"FINAL r={r} seed={SEED}: {v:.4f}")
json.dump({"r": r, "exps": AP.EXPS, "x": [float(t) for t in x], "val": float(v)}, open(f"advlocal_{r}_{SEED}.json", "w"))

