#!/usr/bin/env python3
"""2-level CEGAR for the union thresholds whose whole pool failed 5-colouring (d1_union.jsonl).  Usage: d1_union_cegar.py IN OUT"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, subprocess, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/code')
import d1
inp, out = sys.argv[1], sys.argv[2]
rows = [json.loads(l) for l in open(inp)]; bad = [r for r in rows if r['conf'] > 0]
def orbit_pts(name):
    # regenerate only the needed orbit (keeping all H4 orbits as Fraction tuples exceeds the  cap)
    g = name.split(':')[0]
    for nm, f, pts, vt in d1.sets_for(g):
        if nm == name:
            d1.set_field(f); wf = d1.WF[f]
            X = np.array([[float(u.a) + float(u.b) * wf for u in q] for q in pts]); return X - X.mean(0)
done = set()
try:
    for l in open(out): d = json.loads(l); done.add((d['O1'], d['O2'], d['t'], d['s']))
except FileNotFoundError: pass
for r in bad:
    key = (r['O1'], r['O2'], r['t'], r['s'])
    if key in done: continue
    X = np.vstack([orbit_pts(r['O1']), float(Fr(r['t'])) * orbit_pts(r['O2'])])
    fn = (_paths_os.path.join(_paths_tmp(), 'union_%d.npy')) % abs(hash(key)); np.save(fn, X)
    sv = X; nr = (sv * sv).sum(1); D = nr[:, None] + nr[None, :] - 2 * sv @ sv.T
    s_exact = float(D.flat[np.argmin(np.abs(D - r['s']))])
    p = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '260', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', 'file:%s:%r' % (fn, s_exact), '5', '4000', '1', '0'], capture_output=True, text=True, timeout=30000)
    lines = [json.loads(l) for l in p.stdout.split('\n') if l.startswith('{')]
    res = next((l for l in lines if 'result' in l), {'result': 'ERR', 'err': p.stderr[-200:]})
    with open(out, 'a') as f: f.write(json.dumps(r | {('sec' if k == 's' else k): v for k, v in res.items()}) + '\n')
