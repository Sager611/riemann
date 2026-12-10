#!/usr/bin/env python3
"""D1 local graphs by SAT, memory-lean (packed compatibility bits).  For an open threshold s of an orbit (vertex-transitive):
a counterexample would contain a 6-critical compatible subset S (all pairs at squared distance <= s) through x0 and, since x0 has
a neighbour y in S, S lies in the lens of x0 and y.  Every vertex of S has >= 5 S-neighbours that are pairwise compatible (prune).
If every pruned lens graph is 5-colourable (kissat SAT), the threshold is dead.  Kupavskii (s < 2r^2) and Lemma N (s = 2r^2)
thresholds are skipped.  Usage: d1_local_sat2.py WORKER NWORKERS TL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, time, os, subprocess, tempfile
import numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
from cegar import has_clique
from tabu import colour_tabu
W, NW, TL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
OUT = (_paths_os.environ.get('RIEMANN_PATH_9F198AEBC7', 'input-9f198aebc7.jsonl'))
res = [json.loads(l) for l in open((_paths_os.environ.get('RIEMANN_PATH_B73F000358', 'input-b73f000358.jsonl')))]
done = set()
for fn in ((_paths_os.environ.get('RIEMANN_PATH_A4DF059A85', 'input-a4df059a85.out')), (_paths_os.environ.get('RIEMANN_PATH_B5FBACD65F', 'input-b5fbacd65f.jsonl')), OUT):
    if not os.path.exists(fn): continue
    for line in open(fn):
        try: r = json.loads(line)
        except Exception: continue
        if r.get('result') in ('UNSAT', 'SAT', 'KUP', 'ORTH', 'LENS_UNSAT', 'LENS_TIME'): done.add((r['set'], round(r['s'], 4)))
todo = sorted((r['set'], b['key'], b['s']) for r in res for b in r.get('bad', []))
todo = [t for t in todo if (t[0], round(t[2], 4)) not in done]
mine = [t for i, t in enumerate(todo) if i % NW == W]
print(json.dumps({'worker': W, 'todo': len(todo), 'mine': len(mine)}), flush=True)
def sat5(m, U, V, tl):
    k = 5
    adj = [[] for _ in range(m)]
    for a, b in zip(U.tolist(), V.tolist()): adj[a].append(b); adj[b].append(a)
    cl = []
    if len(U):
        v0 = max(range(m), key=lambda x: len(adj[x])); cl = [v0]; cand = set(adj[v0])
        while cand and len(cl) < 5:
            w = max(cand, key=lambda x: len(cand & set(adj[x]))); cl.append(w); cand &= set(adj[w])
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (k * m, m + k * len(U) + len(cl)))
        base = (k * np.arange(m))[:, None] + np.arange(1, k + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(m, np.int64)], fmt='%d')
        U64, V64 = U.astype(np.int64), V.astype(np.int64)
        for c in range(k):
            for s0 in range(0, len(U), 200000):
                u = U64[s0:s0 + 200000]; v = V64[s0:s0 + 200000]
                np.savetxt(f, np.c_[-(k * u + c + 1), -(k * v + c + 1), np.zeros(len(u), np.int64)], fmt='%d')
        for i, v in enumerate(cl): f.write('%d 0\n' % (k * v + i + 1))
    try:
        p = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=tl); rc = p.returncode
    except subprocess.TimeoutExpired:
        rc = -1
    (os.path.exists(fn) and os.remove(fn))
    return {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc)
cache = {}
for name, key, sv in mine:
    g = name.split(':')[0]
    if g not in cache: cache[g] = {nm: (field, pts) for nm, field, pts, vt in d1.sets_for(g)}
    field, pts = cache[g][name]; d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]
    fv = lambda k, wf=wf: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(k))
    r2 = sum(float(x.a + x.b * wf) ** 2 if hasattr(x, 'a') else float(x) ** 2 for x in pts[0])
    if sv < 2 * r2 * (1 - 1e-9) or abs(sv - 2 * r2) <= 1e-9 * sv:
        rec = {'set': name, 's': round(sv, 6), 'result': 'KUP' if sv < 2 * r2 * (1 - 1e-9) else 'ORTH', 'ratio': round(sv / (2 * r2), 6)}
        open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); continue
    t0 = time.time()
    DA, DB = d1.sqd_block(X, 0, 1); kk = d1.keys_of(DA[0], DB[0]); vals = np.array([fv(int(t)) for t in kk]); tol = 1e-9 * max(1.0, abs(sv))
    L = np.flatnonzero(vals <= sv + tol); Y = X[L]; m = len(L); root = int(np.flatnonzero(L == 0)[0])
    UU, VV = [], []; PB = np.zeros((m, (m + 7) // 8), np.uint8); ka, kb = d1.unkey(key)
    for i0 in range(0, m, 64):
        DA, DB = d1.sqd_block(Y, i0, min(m, i0 + 64)); F = DA.astype(float) + DB.astype(float) * wf
        EQb = (DA == ka) & (DB == kb)
        assert not np.any((np.abs(F - sv) <= tol) & ~EQb), 'float tie'
        ii, jj = np.nonzero(EQb); s_ = jj > ii + i0; UU.append(ii[s_] + i0); VV.append(jj[s_])
        PB[i0:i0 + 64] = np.packbits(F > sv + tol, axis=1); del DA, DB, F, EQb
    U = np.concatenate(UU).astype(np.int32); V = np.concatenate(VV).astype(np.int32)
    if os.environ.get('D1DBG'): print(json.dumps({'set': name, 's': sv, 'm': m, 'edges': len(U), 'graph_sec': round(time.time() - t0, 1)}), flush=True)
    bad_row = lambda v: np.unpackbits(PB[v], count=m).astype(bool)
    adj = [[] for _ in range(m)]
    for a, b in zip(U.tolist(), V.tolist()): adj[a].append(b); adj[b].append(a)
    NB = [np.array(sorted(adj[v]), dtype=np.int64) for v in range(m)]
    CV = []
    for v in range(m):
        nb = NB[v]
        CV.append(~np.array([np.unpackbits(PB[w], count=m)[nb].astype(bool) for w in nb]) if len(nb) >= 5 else None)
    if os.environ.get('D1DBG'): print(json.dumps({'cv_sec': round(time.time() - t0, 1)}), flush=True)
    def prune(cands):
        """cands: boolean array of allowed vertices; returns alive (vertices with >= 5 allowed neighbours containing a compatible 5-set); worklist"""
        alive = cands.copy(); queue = list(np.flatnonzero(alive)); inq = alive.copy()
        while queue:
            v = queue.pop(); inq[v] = False
            if not alive[v]: continue
            nb = NB[v]; sel = np.flatnonzero(alive[nb]) if len(nb) else []
            ok = len(sel) >= 5 and has_clique(CV[v][np.ix_(sel, sel)], list(range(len(sel))), 5)
            if not ok:
                alive[v] = False
                for w in nb:
                    if alive[w] and not inq[w]: queue.append(int(w)); inq[w] = True
        return alive
    alive0 = prune(np.ones(m, bool))
    if os.environ.get('D1DBG'): print(json.dumps({'alive0': int(alive0.sum()), 'prune_sec': round(time.time() - t0, 1)}), flush=True)
    nbs = sorted(w for w in set(adj[root]) if alive0[w]) if alive0[root] else []
    out = {'SAT': 0, 'UNSAT': 0, 'TIME': 0}; br = bad_row(root)
    for y in nbs:
        keep = ~br & ~bad_row(y) & alive0; keep[root] = keep[y] = True
        al = prune(keep)
        if not (al[root] and al[y]): out['SAT'] += 1; continue
        idx = np.flatnonzero(al); loc = -np.ones(m, int); loc[idx] = np.arange(len(idx)); e = al[U] & al[V]
        t1 = time.time(); Ul, Vl = loc[U[e]].astype(np.int32), loc[V[e]].astype(np.int32); st = None
        for sd in range(1, 4):
            c_, conf = colour_tabu(len(idx), Ul, Vl, 5, iters=200000 * sd, seed=sd)
            if conf == 0:
                c_ = np.asarray(c_); assert (c_[Ul] != c_[Vl]).all(); st = 'SAT'; break
        if st is None: st = sat5(len(idx), Ul, Vl, TL)
        if os.environ.get('D1DBG'): print(json.dumps({'y': int(y), 'lens': int(keep.sum()), 'alive': len(idx), 'edges': int(e.sum()), 'st': st, 'sat_sec': round(time.time() - t1, 1), 'sec': round(time.time() - t0, 1)}), flush=True)
        out[st if st in out else 'TIME'] += 1
        if st != 'SAT': break
    result = 'SAT' if out['SAT'] == len(nbs) or not alive0[root] else ('LENS_UNSAT' if out['UNSAT'] else 'LENS_TIME')
    rec = {'set': name, 's': round(sv, 6), 'L': m, 'edges': len(U), 'result': result, 'ratio': round(sv / (2 * r2), 6), 'sec': round(time.time() - t0, 1), 'lens': out, 'nbs': len(nbs)}
    open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True)
    del PB, adj, U, V
