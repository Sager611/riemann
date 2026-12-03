r"""f23_X.py - F23 normal cover (F23.md) on a finite set's EXACT witnessed directions: cell(y) = unit directions y - z over the unit
partners z of y (|y - z| = 1) plus y/|y| when |y| = R.  For k0 in {0,1,2} and phi on a grid: fraction of phi where every cell fits
one O-set (depth <= 0) and the best slack.  Usage: f23_X.py STEP files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
src = open('Borsuk/agents/open3b/f23.py').read().split('# test bodies')[0].replace('STEP, NA = float(sys.argv[1]), int(sys.argv[2])', 'STEP = 0; NA = 0')
exec(src)
STEP = float(sys.argv[1])
for f in sys.argv[2:]:
    X = np.load(f)[:, :4]
    if np.abs(X[:3] - P).max() > 1e-9: print(f, 'contacts differ from c3b.P'); continue
    sq = (X * X).sum(1)
    cells = []
    for i in range(len(X)):
        d2 = ((X - X[i]) ** 2).sum(1)
        dirs = [X[i] - X[j] for j in np.flatnonzero(np.abs(d2 - 1) < 1e-9)]
        if abs(np.sqrt(sq[i]) - R) < 1e-9: dirs.append(X[i] / R)
        if dirs: cells.append(np.array(dirs) / np.linalg.norm(dirs, axis=1, keepdims=True))
    print(f'{f.split("/")[-1]}: {len(X)} points, {len(cells)} witnessed cells, {sum(len(c) for c in cells)} directions', flush=True)
    for k0 in range(3):
        fit = []; best = -1e9
        for phi in np.arange(0, 120, STEP):
            V = frame23(k0, phi); dep = depth_body(cells, V, caps_for(V, k0)); fit.append(dep <= 0); best = max(best, -dep)
        print(f'   k0 {k0}: fitting fraction of phi {np.mean(fit):.3f} (grid {STEP} deg over the 120-deg period), best slack {best:.3f} deg', flush=True)
