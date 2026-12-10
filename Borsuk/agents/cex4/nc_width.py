#!/usr/bin/env python3
"""cex4: misfit β-sets of MAXIMAL cells (lens samples + ŷ) for circumsphere points of the crux, as a function of |b| (Π-part):
blocked fraction, widest contiguous blocked run, and the range of β − φ_y (φ_y = Π-angle of y).  Tests the numerical premise of open3b's
NC proof programme step 1 (pole blocking half-width ≈ 37°).  Usage: nc_width.py (fixed sizes)"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, os, json
sys.argv = ['x', '10', '6', '72', '0', '9', (_paths_os.path.join(_paths_tmp(), 'nc_width_dummy'))]
src = open('Borsuk/agents/cex4/nc_block.py').read().split('grid = list(')[0]
exec(src)
NB = 360; betas = np.linspace(0, 2*np.pi, NB, endpoint=False)
FRS = [frame(b) for b in betas]
def misfit_set(y, nl=5000):
    L = lens_dirs(y, nl)
    if len(L) < 30: return None
    S = np.vstack([(y / R)[None], L])           # maximal cell sample (lens directions + y-hat); lens may be non-convex, use samples only
    return np.array([outside(F, S).any(0).all() for F in FRS])
rows = []
for y in rand_y(400):
    b = y[2:]; nb = np.linalg.norm(b)
    m = misfit_set(y)
    if m is None or not m.any(): rows.append((nb, 0, None, None)); continue
    phy = np.degrees(np.arctan2(b[1], b[0])); bb = np.degrees(betas[m])
    rel = (bb - phy + 180) % 360 - 180         # relative angle beta - phi_y in (-180, 180]
    # widest contiguous blocked run (circular)
    mm = np.r_[m, m]; best = run = 0
    for v in mm:
        run = run + 1 if v else 0; best = max(best, run)
    rows.append((nb, m.mean(), min(best, NB) * 360 / NB, (rel.min(), rel.max())))
rows_b = [r for r in rows if r[1] > 0]
print('points', len(rows), 'misfitting', len(rows_b))
for lo, hi in ((0, 0.35), (0.35, 0.45), (0.45, 0.55), (0.55, 0.6)):
    sel = [r for r in rows_b if lo <= r[0] < hi]
    if sel: print('|b| in [%.2f,%.2f): n %d  max blocked frac %.3f  max contiguous width %.1f deg' % (lo, hi, len(sel), max(r[1] for r in sel), max(r[2] for r in sel)))
top = sorted(rows_b, key=lambda r: -r[1])[:8]
for r in top: print('|b| %.3f  blocked %.3f  widest run %.1f  rel-angle range %s' % (r[0], r[1], r[2], (round(r[3][0], 1), round(r[3][1], 1))))
