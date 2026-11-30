#!/usr/bin/env python3
"""Cache one orbit of d1.sets_for(GROUP) as float64 .npy (centred), one process per orbit (memory cap).
Usage: d1_orbit_cache.py NAME   ->  Borsuk/.scratch/orb_<NAME with : replaced by _>.npy"""
import sys, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
name = sys.argv[1]; g = name.split(':')[0]
for nm, f, pts, vt in d1.sets_for(g):
    if nm == name:
        d1.set_field(f); wf = d1.WF[f]
        X = np.array([[float(u.a) + float(u.b) * wf for u in q] for q in pts]); X -= X.mean(0)
        np.save('Borsuk/.scratch/orb_%s.npy' % name.replace(':', '_'), X); print(name, X.shape); break
