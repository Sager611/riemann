import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
def build(eps, s, dirs_crown=(180, 300, 60), tdirs=(0, 120, 240), Rt=None):
    X = [c3b.P[k] for k in range(3)]
    R = c3b.R; Rt = R if Rt is None else Rt
    for b in tdirs: X.append(np.array([0, 0, Rt * np.cos(np.radians(b)), Rt * np.sin(np.radians(b))]))
    for k in range(3):
        for g in dirs_crown:
            a = (1 - eps) * c3b.P2[k]; X.append(np.r_[a, s * np.cos(np.radians(g)), s * np.sin(np.radians(g))])
    return np.array(X)
for eps, s in [(0.1, 0.25), (0.1, 0.24), (0.12, 0.26), (0.09, 0.23)]:
    X = build(eps, s)
    D = np.sqrt(c3b.dist2(X))
    print('eps', eps, 's', s, 'max dist', round(D.max(), 4), 'admissible', c3b.admissible(X, 1e-9), 'min dist contacts->|x|', round(np.max(np.sum(X*X,1)), 4))
    t, col = c3b.max_margin(X, 0.5, 1.0, 14)
    print('   t* =', round(t, 4), 'colouring', col)

