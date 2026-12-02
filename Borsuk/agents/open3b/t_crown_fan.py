import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
exec(open('Borsuk/agents/open3b/t_crown.py').read().split('for eps, s in')[0])
sys.argv = ['x', 'eval']
exec(open('Borsuk/agents/open3b/cafan.py').read().split("if sys.argv[1] == 'eval':")[0])
from scipy.optimize import minimize
for eps, s in [(0.1, 0.25), (0.1, 0.24), (0.12, 0.26)]:
    X = build(eps, s); D = np.sqrt(c3b.dist2(X))
    print('eps', eps, 's', s, 'crown-to-opposite-pole distance', round(D[3, 7], 4), 'admissible', c3b.admissible(X, 1e-9))
    # apex 0 family
    vals = [worst(X, D, np.r_[phi, 0, 0, 0, 0]) for phi in np.linspace(0, 2*np.pi, 720, endpoint=False)]
    print('   apex 0: min over phi of worst cell', round(min(vals), 4))
    val, prm = best_fan(X, D, 144, 10)
    print('   with apex: best', round(val, 4), 'phi', round(np.degrees(prm[0]) % 360, 1), 'apex', np.round(prm[1:], 3))
    # full simplex fans (10 params): reuse fan_test approach quickly

