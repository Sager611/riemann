#!/usr/bin/env python3
"""D2 remainder by recursive lenses: lattice LAT, squared diameter s; for each point-group representative y of the
origin's s-neighbours, export the lens B(0) n B(y) and run lens_rec.py with K = n + 1.  Usage: d2_rec.py LAT s DEPTH"""
import sys, json, subprocess, itertools, numpy as np
lat, s, DEPTH = sys.argv[1], int(sys.argv[2]), sys.argv[3]
dim = 4 if lat in ('A4', 'A4s') else (8 if lat == 'E8' else int(lat[1:])); K = dim + 1
def member(w):
    if lat[0] == 'Z': return True
    if lat[0] == 'D': return sum(w) % 2 == 0
    if lat == 'E8': return (all(x % 2 == 0 for x in w) or all(x % 2 for x in w)) and sum(w) % 4 == 0
    return True
R = int(np.floor(np.sqrt(s))); P = []
for v in itertools.product(range(-R, R + 1), repeat=dim):
    w = v if lat not in ('A4', 'A4s') else (*v, -sum(v))
    if sum(x * x for x in w) == s and member(w): P.append(w)
def rep(w):
    if lat[0] in 'ZD': return tuple(sorted(abs(x) for x in w))
    return min(tuple(sorted(w)), tuple(sorted(-x for x in w)))
reps = {}
for w in P: reps.setdefault(rep(w), w)
for key, y in sorted(reps.items()):
    ys = ','.join(map(str, y)); fn = 'Borsuk/.scratch/ll_%s_%d_%s.npy' % (lat, s, ys.replace(',', '_').replace('-', 'm'))
    o = subprocess.run(['uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/latlens_export.py', lat, str(s), ys, fn], capture_output=True, text=True).stdout.split()
    n_, i0, iy = map(int, o)
    print(lat, s, ys, 'lens', n_, flush=True)
    subprocess.run(['uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/lens_rec.py', fn, str(s), str(i0), str(iy), str(K), '4000', DEPTH, 'Borsuk/.scratch/lens_rec.jsonl', '%s_%d_%s' % (lat, s, ys)])
