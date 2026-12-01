#!/usr/bin/env python3
"""Prepare a CEGAR start: load points (p7_adv json: P, x, y; or .npy), scale to diameter 1, make every pair with
d >= 1 - THR exactly 1 (realise with all points movable), save .npy.  Usage: prep_start.py IN OUT [THR]"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from cegar_grow import d2m, realise, edges_of, circumr2, colour, rig_slack
fin, fout = sys.argv[1], sys.argv[2]; THR = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
if fin.endswith('.json'):
    J = json.load(open(fin)); X = np.vstack([np.array(J['P']), J['x'], J['y']])
else:
    X = np.load(fin)
X = X - X.mean(0); D = np.sqrt(np.maximum(d2m(X), 0)); X = X / D.max()
D = np.sqrt(np.maximum(d2m(X), 0)); iu = np.triu_indices(len(X), 1)
E = [(int(i), int(j)) for i, j in zip(*iu) if D[i, j] > 1 - THR]
Y, info = realise(X, E)
if Y is None:
    print('realise failed', info); sys.exit(1)
E = edges_of(Y); r2, _ = circumr2(Y); sl = rig_slack(Y, E)
print(json.dumps({'N': len(Y), 'E': len(E), 'r': round(r2, 6), 'slack_stress': sl, 'colourable': colour(len(Y), E) is not None, 'move': float(np.abs(Y - X).max())}))
np.save(fout, Y)
