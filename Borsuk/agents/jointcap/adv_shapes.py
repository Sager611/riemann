import sys
import numpy as np
sys.argv = ['adv_poly.py', sys.argv[1], '0', '1']
import adv_poly as AP

idx = {e: b for b, e in enumerate(AP.EXPS)}


def poly(terms):
    c = np.zeros(AP.NB)
    for e, v in terms:
        c[idx[e]] += v
    return c


shapes = {
    "Re z1^3": [((3, 0, 0, 0), 1), ((1, 2, 0, 0), -3)],
    "Re z1^3 + Re z2^3": [((3, 0, 0, 0), 1), ((1, 2, 0, 0), -3), ((0, 0, 3, 0), 1), ((0, 0, 1, 2), -3)],
    "u1 u2 u3": [((1, 1, 1, 0), 1)],
    "u1^3 (zonal cubic)": [((3, 0, 0, 0), 1)],
    "u1^5": [((5, 0, 0, 0), 1)],
    "u1 u2 u3 + u4^3": [((1, 1, 1, 0), 1), ((0, 0, 0, 3), 0.5)],
    "Re z1^5": [((5, 0, 0, 0), 1), ((3, 2, 0, 0), -10), ((1, 4, 0, 0), 5)],
}
best_all = []
for name, terms in shapes.items():
    c = poly(terms)
    best = (0, None)
    for tt in [0.25, 0.5, 0.75, 1.0]:
        for lin in [0.0, 0.05, 0.1, 0.15, 0.2]:
            for dirn in [np.array([1.0, 0, 0, 0]), np.array([0, 0, 0, 1.0]), np.array([0.5, 0.5, 0.5, 0.5])]:
                x = np.concatenate([lin * dirn, [tt], c])
                v, a = AP.score(x)
                if v > best[0]:
                    best = (v, (tt, lin, tuple(dirn), round(a, 4)))
    print(f"{name:25s}: best 15 E[psi] = {best[0]:.4f} at (t, |lin|, dir, amp) = {best[1]}", flush=True)

