#!/usr/bin/env python3
"""Verify that four H4 orbit thresholds at diametral angle 120 deg have 5-colourable diameter graphs on the WHOLE orbit
(hence every subset is 5-colourable): exact Z[phi] squared distances (Borsuk/code/d1.py), colourings in this folder.
Usage (repo root): uv run --no-project --with numpy --with python-sat python Borsuk/certs/d1_120/check.py"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'code'))
import d1
here = os.path.dirname(os.path.abspath(__file__)); ok_all = True
for name, s_t, fn in [('H4:023', 998.990683, 'H4023_999.npy'), ('H4:013', 1139.48913, 'H4013_1139.npy'),
                      ('H4:123', 1519.31884, 'H4123_1519.npy'), ('H4:0123', 1961.981366, 'H40123_1962.npy')]:
    for nm, field, pts, vt in d1.sets_for('H4'):
        if nm == name: break
    d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]; n = len(X)
    DA, DB = d1.sqd_block(X, 0, 1); vals = DA[0] + DB[0] * wf
    k0 = int(np.argmin(np.abs(vals - s_t))); ka, kb = int(DA[0][k0]), int(DB[0][k0])
    c = np.load(os.path.join(here, fn)); assert len(c) == n and c.min() >= 0 and c.max() <= 4
    bad = 0; ne = 0
    for i0 in range(0, n, 64):
        A, B = d1.sqd_block(X, i0, min(n, i0 + 64)); ii, jj = np.nonzero((A == ka) & (B == kb)); ii = ii + i0
        ne += len(ii); bad += int(np.sum(c[ii] == c[jj]))
    ok = bad == 0; ok_all &= ok
    print(json.dumps({'set': name, 's': round(float(vals[k0]), 6), 'points': n, 'diametral_pairs': ne // 2, 'monochromatic': bad, 'ok': ok}))
print(json.dumps({'VERIFIED': bool(ok_all)})); sys.exit(0 if ok_all else 1)
