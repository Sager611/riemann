#!/usr/bin/env python3
"""D1 for n = 5..8: run nonobtuse_cegar over Weyl orbits and every inner-product threshold (angle > 90 deg),
target chi >= n + 2 (K = n + 1), K_n cliques forbidden (Lemma K in the lift).  Appends results to OUT.
Usage: dn_orbits_drv.py N OUT W NW"""
import os as _paths_os
import sys, json, subprocess, itertools, numpy as np, os
n, out, W, NW = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
def orbit(v, signs):
    s = set()
    for pm in set(itertools.permutations(v)):
        for sg in itertools.product((1, -1), repeat=len(v)):
            if signs == 'even' and sum(1 for x, g in zip(pm, sg) if x != 0 and g < 0) % 2: continue
            if signs == 'none' and any(g < 0 for g in sg): continue
            s.add(tuple(x * g for x, g in zip(pm, sg)))
    return np.array(sorted(s), np.int64)
base = {5: [(1,1,0,0,0), (1,1,1,0,0), (1,1,1,1,0), (1,1,1,1,1), (2,1,0,0,0), (2,1,1,0,0), (2,1,1,1,0), (2,1,1,1,1), (2,2,1,0,0), (3,1,1,1,1), (2,2,1,1,0), (3,1,1,0,0)],
        6: [(1,1,0,0,0,0), (1,1,1,0,0,0), (1,1,1,1,0,0), (1,1,1,1,1,0), (1,1,1,1,1,1), (2,1,0,0,0,0), (2,1,1,0,0,0)],
        7: [(1,1,0,0,0,0,0), (1,1,1,0,0,0,0), (1,1,1,1,0,0,0), (1,1,1,1,1,1,1), (2,1,0,0,0,0,0)],
        8: [(1,1,0,0,0,0,0,0), (1,1,1,0,0,0,0,0), (1,1,1,1,0,0,0,0), (1,1,1,1,1,1,1,1), (2,1,0,0,0,0,0,0)]}[n]
abase = {5: [(1,-1,0,0,0,0), (1,1,-1,-1,0,0), (2,-1,-1,0,0,0), (1,1,1,-1,-1,-1), (2,1,-1,-1,-1,0), (3,-1,-1,-1,0,0), (2,2,-1,-1,-1,-1), (2,1,0,-1,-1,-1)],
         6: [(1,-1,0,0,0,0,0), (1,1,-1,-1,0,0,0), (2,-1,-1,0,0,0,0), (1,1,1,-1,-1,-1,0), (3,-1,-1,-1,0,0,0)],
         7: [(1,-1,0,0,0,0,0,0), (1,1,-1,-1,0,0,0,0), (2,-1,-1,0,0,0,0,0), (1,1,1,1,-1,-1,-1,-1)],
         8: [(1,-1,0,0,0,0,0,0,0), (1,1,-1,-1,0,0,0,0,0), (2,-1,-1,0,0,0,0,0,0), (2,2,2,-1,-1,-1,-1,-1,-1)]}[n]
jobs = []
for v in abase:
    V = orbit(v, 'none'); G = V @ V.T; nn = int(V[0] @ V[0])
    for t in sorted(set(G[np.triu_indices(len(V), 1)].tolist())):
        if -nn < t < 0: jobs.append(('a' + str(n) + ':' + ','.join(map(str, v)), t, len(V)))
for v in base:
    for kind in (['b', 'd'] if all(x % 2 for x in v) else ['b']):
        V = orbit(v, 'all' if kind == 'b' else 'even'); G = V @ V.T; nn = int(V[0] @ V[0])
        for t in sorted(set(G[np.triu_indices(len(V), 1)].tolist())):
            if -nn < t < 0: jobs.append((kind + str(n) + ':' + ','.join(map(str, v)), t, len(V)))
if n == 7: jobs.append(('e7', -4, 126))
if n == 8:
    jobs += [('e8', -4, 240), ('e8', 0, 240), ('e8s2', 0, 2160), ('e8s2', -4, 2160), ('e8s2', -8, 2160), ('e8s2', -12, 2160)]
jobs.sort(key=lambda j: j[2])
done = set()
if os.path.exists(out):
    for l in open(out):
        try: d = json.loads(l); done.add((d['pool'], d['THR']))
        except Exception: pass
for i, (pool, t, sz) in enumerate(jobs):
    if i % NW != W or (pool, t) in done: continue
    r = subprocess.run(['bash', (_paths_os.environ.get('RIEMANN_PATH_800FC4CD4A', 'input-800fc4cd4a.sh')), '260', '20000', 'uv', 'run', '--no-project', '--with', 'numpy', '--with', 'python-sat', 'python', 'Borsuk/code/nonobtuse_cegar.py', pool, str(n + 1), '200000', '1', str(n), str(t)], capture_output=True, text=True, timeout=20000)
    lines = [json.loads(l) for l in r.stdout.split('\n') if l.startswith('{')]
    res = next((l for l in lines if 'result' in l), {'result': 'ERR', 'err': r.stderr[-300:]})
    with open(out, 'a') as f: f.write(json.dumps({'pool': pool, 'THR': t, 'size': sz} | res) + '\n')
