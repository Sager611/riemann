#!/usr/bin/env python3
"""Lens CEGAR for a lattice threshold: neighbours y of the origin at squared distance s, one per orbit of the point group
(A4: coordinate permutations and sign in Z^5; Z4/D4: signed permutations), each lens checked by nonobtuse_cegar
(S contains 0 and y).  Every lens NONE => no counterexample of squared diameter s.  Usage: d2_lens_drv.py LAT S K OUT"""
import sys, json, itertools, subprocess, numpy as np
lat, s, K, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
R = int(np.floor(np.sqrt(s))) + 1; reps = set(); dim = 4 if lat in ('A4', 'A4s') else int(lat[1:])
for v in itertools.product(range(-R, R + 1), repeat=dim):
    w = v if lat[0] in 'ZD' else (*v, -sum(v))
    if lat[0] == 'D' and sum(v) % 2: continue
    if sum(x * x for x in w) != s: continue
    if lat == 'A4': key = min(tuple(sorted(w)), tuple(sorted(-x for x in w)))
    else: key = tuple(sorted(abs(x) for x in w))
    reps.add(key)
reps = sorted(reps)
print(json.dumps({'lat': lat, 's': s, 'reps': len(reps)}), flush=True)
for y in reps:
    pool = 'latlens:%s:%d:%s' % (lat, s, ','.join(map(str, y)))
    r = subprocess.run(['uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', pool, str(K), '1000000', '1', '0'], capture_output=True, text=True, timeout=40000)
    lines = [json.loads(l) for l in r.stdout.split('\n') if l.startswith('{')]
    res = next((l for l in lines if 'result' in l), {'result': 'ERR', 'err': r.stderr[-300:]})
    info = next((l for l in lines if 'N' in l), {})
    res = {('sec' if k == 's' else k): v for k, v in res.items()}
    with open(out, 'a') as f: f.write(json.dumps({'lat': lat, 'thr': s, 'y': list(y), 'N': info.get('N')} | res) + '\n')
