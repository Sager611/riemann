"""f23_poles.py - falsification of F23 by pole families: poles (0, R e(ψ)) at the Π-angles PSIS with W-crowns y − (−½ p̂_k, (√3/2) b̂) and the
contacts; checks admissibility; witnessed cells (exact unit pairs + ŷ); F23 blocked fraction per free contact k0 (φ grid STEP).
Usage: f23_poles.py STEP PSIS..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
exec(open('Borsuk/agents/open3b/f23.py').read().split('# test bodies')[0].replace('STEP, NA = float(sys.argv[1]), int(sys.argv[2])', 'STEP = float(sys.argv[1]); NA = 0'))
for spec in sys.argv[2:]:
    psis = [float(x) for x in spec.split(',')]
    pts = [p for p in P]
    for ps in psis:
        e = np.array([np.cos(np.radians(ps)), np.sin(np.radians(ps))]); y = np.r_[0, 0, R * e]; pts.append(y)
        for k in range(3): pts.append(y - np.r_[-0.5 * PH[k, :2], (np.sqrt(3) / 2) * e])
    X = np.array(pts); D = np.sqrt(c3b.dist2(X)); n = len(X)
    adm = D.max() <= 1 + 1e-9 and np.all(np.linalg.norm(X, axis=1) <= R + 1e-12)
    cells = []
    for i in range(n):
        dirs = [X[i] - X[j] for j in range(n) if abs(D[i, j] - 1) < 1e-9]
        if abs(np.linalg.norm(X[i]) - R) < 1e-9: dirs.append(X[i] / R)
        if len(dirs) >= 2: cells.append(np.array(dirs) / np.linalg.norm(dirs, axis=1, keepdims=True))
    grid = np.arange(0, 360, STEP); out = []
    for k0 in range(3):
        dv = np.array([depth_body(cells, frame23(k0, phi), caps_for(frame23(k0, phi), k0)) for phi in grid])
        out.append((float(np.mean(dv >= 0)), float(dv.min())))
    print(f'poles at {psis}: n = {n}, diam = {D.max():.6f}, admissible {adm}; F23 blocked fraction per k0 ' + ', '.join(f'{b:.3f} (best slack {-s:.2f}°)' for b, s in out), flush=True)
