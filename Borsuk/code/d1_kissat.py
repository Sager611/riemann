#!/usr/bin/env python3
"""D1 hard thresholds, second pass: kissat 5-colourability of the local graphs H_s[L_s] that tabu did not colour.
SAT (colouring checked edge by edge) = threshold resolved (no subset with diameter sqrt(s) and a non-5-colourable
diameter graph); UNSAT = input for the subset CEGAR d1_cegar.py.  Usage: python d1_kissat.py RESULTS.jsonl [TL]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, time, subprocess, os
import numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
src = sys.argv[1]; TL = int(sys.argv[2]) if len(sys.argv) > 2 else 900
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat'))
todo = {}
for line in open(src):
    r = json.loads(line)
    for b in r.get('bad', []): todo.setdefault(r['set'], {})[b['key']] = b['s']
done = set()
if os.path.exists((_paths_os.environ.get('RIEMANN_PATH_116F6F49BE', 'input-116f6f49be.jsonl'))):
    for line in open((_paths_os.environ.get('RIEMANN_PATH_116F6F49BE', 'input-116f6f49be.jsonl'))): r = json.loads(line); done.add((r['set'], r['key']))
out = open((_paths_os.environ.get('RIEMANN_PATH_116F6F49BE', 'input-116f6f49be.jsonl')), 'a')
def kissat5(m, U, V):
    fn = (_paths_os.path.join(_paths_tmp(), 'd1k_%d.cnf')) % os.getpid()
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (5 * m, m + 5 * len(U)))
        for v in range(m): f.write(' '.join(str(5 * v + c + 1) for c in range(5)) + ' 0\n')
        for c in range(5):
            np.savetxt(f, np.c_[-(5 * U + c + 1), -(5 * V + c + 1), np.zeros(len(U), int)], fmt='%d')
    try: r = subprocess.run([KIS, '-q', fn], capture_output=True, text=True, timeout=TL)
    except subprocess.TimeoutExpired: os.path.exists(fn) and os.remove(fn); return 'TIME', None
    os.path.exists(fn) and os.remove(fn)
    if r.returncode == 20: return 'UNSAT', None
    if r.returncode != 10: return 'ERR%d' % r.returncode, None
    lit = [int(x) for l in r.stdout.splitlines() if l.startswith('v') for x in l[1:].split()]
    col = np.full(m, -1)
    for x in lit:
        if x > 0: v, c = divmod(x - 1, 5); col[v] = c if col[v] < 0 else col[v]
    assert (col >= 0).all() and (col[U] != col[V]).all(); return 'SAT', None
for g in sorted({s.split(':')[0] for s in todo}):
    for name, field, pts, vt in d1.sets_for(g):
        if name not in todo: continue
        keys = [k for k in todo[name] if (name, k) not in done]
        if not keys: continue
        d1.set_field(field); X = d1.to_int(pts); n = len(X)
        DA, DB = d1.sqd_block(X, 0, 1); k0 = d1.keys_of(DA[0], DB[0]); wf = d1.WF[field]
        fv = lambda key: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(int(key)))
        v0 = np.array([fv(int(t)) for t in k0]); v0[0] = -1
        for key in keys:
            t0 = time.time(); sv = todo[name][key]; tol = 1e-9 * max(1, abs(sv))
            inball = v0 <= sv + tol; L = np.flatnonzero(inball); loc = -np.ones(n, np.int64); loc[L] = np.arange(len(L))
            Y = X[L]; m = len(L); UU, VV = [], []
            for i0 in range(0, m, 64):
                DA, DB = d1.sqd_block(Y, i0, min(m, i0 + 64)); K = d1.keys_of(DA, DB)
                ii, jj = np.nonzero(K == key); ii = ii + i0; s_ = jj > ii; UU.append(ii[s_]); VV.append(jj[s_])
            U = np.concatenate(UU).astype(np.int64); V = np.concatenate(VV).astype(np.int64)
            verts = np.unique(np.concatenate([U, V])); lm = -np.ones(m, np.int64); lm[verts] = np.arange(len(verts))
            st, _ = kissat5(len(verts), lm[U], lm[V])
            rec = {'set': name, 'key': key, 's': sv, 'local_vertices': int(len(verts)), 'edges': int(len(U)), 'kissat': st, 'sec': round(time.time() - t0, 1)}
            print(json.dumps(rec), flush=True); out.write(json.dumps(rec) + '\n'); out.flush()
