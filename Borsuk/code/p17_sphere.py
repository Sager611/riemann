# Spherical Borsuk on S^3: is a sample of the unit sphere 5-colourable with every colour class of angular diameter < theta?
# (edges between points at angle >= theta; CEGAR + kissat from p6_survey).  If yes at theta <= 120 deg with margin, the radial
# partition splits every X with circumradius R <= 1/(2 sin(theta/2)).
import os as _paths_os
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from p6_survey import cegar
M, seed = int(sys.argv[1]), int(sys.argv[2]); thetas = [float(x) for x in sys.argv[3].split(',')]
rng = np.random.default_rng(seed); C = rng.normal(size=(M, 4)); C /= np.linalg.norm(C, axis=1, keepdims=True)
for th in thetas:
    thr = 2 * np.sin(np.radians(th) / 2)     # chord length on the unit sphere
    t0 = time.time(); r = cegar(C, thr, TL=3000, rng=rng, want=True)
    if r[0] == 'COL': np.savez((_paths_os.environ.get('RIEMANN_PATH_560E8B91CF', 'input-560e8b91cf-%d-%d')) % (int(th * 10), seed), pts=r[4], col=r[5])
    print(json.dumps({'theta_deg': th, 'chord': round(float(thr), 4), 'res': r[0] + ':' + str(r[1]), 'sec': round(time.time() - t0)}), flush=True)
