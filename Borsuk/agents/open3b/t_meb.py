import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
def meb(Y):
    """min enclosing ball radius (numerical): minimise max dist via smooth log-sum-exp then refine with Nelder-Mead."""
    c = Y.mean(0)
    for it in range(2000):   # Badoiu-Clarkson
        d = np.linalg.norm(Y - c, axis=1); k = np.argmax(d); c = c + (Y[k] - c) / (it + 2)
    f = lambda c: np.max(np.linalg.norm(Y - c, axis=1))
    res = minimize(f, c, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000})
    return res.fun, res.x
sets = [('cex435', c3b.load_q3('Borsuk/agents/open3/cex_points.txt'))] + [(f.split('/')[-1], np.load(f)) for f in sorted(glob.glob('Borsuk/agents/cex4/aws/dc_*_Y.npy'))] + [(f.split('/')[-1], np.load(f)) for f in sorted(glob.glob('Borsuk/agents/open3b/out/rjadv_*.npy'))]
for name, X in sets:
    t, col = c3b.max_margin(X, 0.6, 1.0, 11)
    radii = [meb(X[col == c])[0] if np.sum(col == c) > 1 else 0 for c in range(5)]
    print(name, len(X), 't*', round(t, 4), 'class circumradii', np.round(radii, 4), flush=True)

