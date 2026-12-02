"""farpairs.py — anatomy of the far pairs of a power diagram at one configuration (agent low5). NUMERICAL."""
import numpy as np, sys, json
sys.path.insert(0, '.')
from geom5 import power_cells, bary0
from fd import cells_diam2
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; w = np.array(json.loads(sys.argv[2]))
wd, xp, xm = cells_diam2(P, r, power_cells(P, w), None, nstart=32, iters=40, seed=5)
Minv = np.linalg.inv(np.vstack([P.T, np.ones(5)]))
def mu(x): return Minv @ np.r_[x, 1.0]
print('lam', np.round(bary0(P), 4), 'edges^2', np.round([((P[a]-P[b])**2).sum() for a in range(5) for b in range(a+1,5)], 3))
for a in range(5):
    x, y = xp[a], xm[a]
    dx = np.sqrt(((P - x) ** 2).sum(1)); dy = np.sqrt(((P - y) ** 2).sum(1))
    print(f"cell {a}: diam {wd[a]:.4f} |x|^2 {x@x:.4f} |y|^2 {y@y:.4f}  mu(x) {np.round(mu(x),3)} mu(y) {np.round(mu(y),3)}")
    print(f"      unit-ball active x: {np.where(dx > 0.9999)[0].tolist()}  y: {np.where(dy > 0.9999)[0].tolist()}  mid |m| {np.linalg.norm((x+y)/2):.4f}")
