import sys
import numpy as np
sys.argv = ['adv_poly.py', sys.argv[1], '0', '1']
import adv_poly as AP
idx = {e: b for b, e in enumerate(AP.EXPS)}
c = np.zeros(AP.NB)
for e, v in [((3, 0, 0, 0), 1), ((1, 2, 0, 0), -3), ((0, 0, 3, 0), 1), ((0, 0, 1, 2), -3)]:
    c[idx[e]] += v
x = np.concatenate([[0, 0, 0, 0, 1.0], c])
vals = [AP.score(x)[0]]
# re-evaluate with fresh samples for a noise estimate
for seed in range(3):
    AP.rng = np.random.default_rng(100 + seed)
    AP.UE = AP.sphere(20000)
    AP.FE = AP.feats(AP.UE, False)
    vals.append(AP.score(x)[0])
print(f"r={sys.argv[1]}: Re z1^3 + Re z2^3, amp {AP.amplitude(c):.5f}: 15 E[psi] = {np.mean(vals):.4f} +- {np.std(vals):.4f} ({np.round(vals,4)})")

