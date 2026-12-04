"""adv_cubic.py (NUMERICAL): maximize the forced Theorem-L* charge 15 E[psi_r] over constant-width bodies h = 1/2 + phi,
phi = <lin,u> + a*P, P in the 16-dim space of odd cubic HARMONIC polynomials on R^4, a = max admissible amplitude (sampled).
(1+1)-ES with restarts.  Usage: python adv_cubic.py r restarts seed"""
import sys
import json
import itertools
import numpy as np
r, RESTARTS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
sys.argv = ['adv_poly.py', r, '0', str(SEED)]
import adv_poly as AP

idx = {e: b for b, e in enumerate(AP.EXPS)}
cub = [e for e in AP.EXPS if sum(e) == 3]
# harmonic projection: Laplacian matrix on cubic monomials -> linear monomials; harmonic = kernel
lin = [e for e in AP.EXPS if sum(e) == 1]
L = np.zeros((len(lin), len(cub)))
for j, e in enumerate(cub):
    for k in range(4):
        if e[k] >= 2:
            ee = list(e)
            ee[k] -= 2
            L[lin.index(tuple(ee)), j] += e[k] * (e[k] - 1)
U, Sv, Vt = np.linalg.svd(L)
HB = Vt[len(lin):]          # basis of harmonic cubics (rows), 16 x 20
assert HB.shape[0] == 16


def to_x(lin4, coef16):
    c = np.zeros(AP.NB)
    cc = coef16 @ HB
    for j, e in enumerate(cub):
        c[idx[e]] = cc[j]
    return np.concatenate([lin4, [1.0], c])


rng = np.random.default_rng(SEED)
best = (-1, None)
for rs in range(RESTARTS):
    lin4 = rng.normal(size=4) * 0.05
    coef = rng.normal(size=16)
    v, a = AP.score(to_x(lin4, coef))
    step = 0.5
    for it in range(500):
        l2 = lin4 + 0.01 * step * rng.normal(size=4) * (rng.random(4) < 0.3)
        c2 = coef + step * rng.normal(size=16) * (rng.random(16) < 0.4)
        v2, a2 = AP.score(to_x(l2, c2))
        if v2 >= v:
            lin4, coef, v, a = l2, c2, v2, a2
            step *= 1.25
        else:
            step *= 0.93
        step = min(max(step, 0.003), 3.0)
    print(f"restart {rs}: {v:.4f} amp {a:.4f} |lin| {np.linalg.norm(lin4):.4f}", flush=True)
    if v > best[0]:
        best = (v, (lin4.tolist(), coef.tolist()))
        json.dump({"r": r, "val": v, "lin": lin4.tolist(), "coef16": coef.tolist(), "HB": HB.tolist(), "cub": cub},
                  open(f"advcubic_{r}_{SEED}.json", "w"))
print(f"BEST r={r}: {best[0]:.4f}")

