import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
# Reuleaux-join rule RJ(alpha, psi0, th4, th5): Pi-far (join angle >= psi0) points by b-sector: [alpha, alpha+th4)->3, [alpha+th4, alpha+th4+th5)->4,
# rest -> contact class by W-sector (nearest contact direction); non-far points -> contact class by W-sector.
def rj_colour(X, alpha, psi0, th4, th5):
    a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); beta = (np.degrees(np.arctan2(b[:, 1], b[:, 0])) - alpha) % 360
    om = np.degrees(np.arctan2(a[:, 1], a[:, 0]))
    wsec = np.argmin(np.abs(((om[:, None] - np.array([90, 210, 330])[None]) + 180) % 360 - 180), 1)
    col = wsec.copy()
    far = psi >= psi0
    col[far & (beta < th4)] = 3
    col[far & (beta >= th4) & (beta < th4 + th5)] = 4
    col[:3] = [0, 1, 2]
    return col
def worst(X, col):
    D = np.sqrt(c3b.dist2(X)); m = 0.0
    for c in range(5):
        I = np.flatnonzero(col == c)
        if len(I) > 1: m = max(m, D[np.ix_(I, I)].max())
    return m
rng = np.random.default_rng(1)
files = sorted(glob.glob('Borsuk/agents/cex4/aws/dc_*_Y.npy'))
sets = [(f.split('/')[-1], np.load(f)) for f in files] + [('cex435', c3b.load_q3('Borsuk/agents/open3/cex_points.txt'))]
for name, X in sets:
    best = (9, None)
    for it in range(3000):
        prm = (rng.uniform(0, 360), rng.uniform(10, 80), rng.uniform(60, 180), rng.uniform(60, 180))
        if prm[2] + prm[3] > 330: continue
        w = worst(X, rj_colour(X, *prm))
        if w < best[0]: best = (w, prm)
    print(name, len(X), 'best RJ worst-diam', round(best[0], 4), 'params', np.round(best[1], 1), flush=True)

