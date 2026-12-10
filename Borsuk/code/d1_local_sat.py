#!/usr/bin/env python3
"""D1 local graphs by SAT: 5-colour H_s[L_s] (pairs of L_s at squared distance exactly s, L_s = ball of radius sqrt(s) around x0)
for the open 'hard' thresholds of d1v2 (tabu failed).  SAT => no subset of the orbit with diameter sqrt(s) is a counterexample
(its diameter graph is an induced subgraph).  Thresholds with s < 2 r^2 are skipped (Kupavskii, arXiv:1306.3910 Thm 2: subsets of
a 3-sphere of radius > 1/sqrt 2 times the diameter have 4-colourable diameter graphs).  Symmetry breaking: a greedy clique gets
colours 0, 1, ...  Usage: d1_local_sat.py WORKER NWORKERS TL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, time, os, subprocess, tempfile
import numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1, d1v2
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
def greedy_clique(m, U, V):
    adj = [set() for _ in range(m)]
    for a, b in zip(U.tolist(), V.tolist()): adj[a].add(b); adj[b].add(a)
    best = []
    for v in sorted(range(m), key=lambda x: -len(adj[x]))[:50]:
        C = [v]; cand = set(adj[v])
        while cand:
            w = max(cand, key=lambda x: len(adj[x] & cand)); C.append(w); cand &= adj[w]
        if len(C) > len(best): best = C
    return best[:5]
def sat5(m, U, V, tl, keep=None):
    k = 5; cl = greedy_clique(m, U, V)
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (k * m, m + k * len(U) + len(cl)))
        base = (k * np.arange(m))[:, None] + np.arange(1, k + 1)[None, :]
        np.savetxt(f, np.c_[base, np.zeros(m, np.int64)], fmt='%d')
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
    st = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc)
    if st == 'UNSAT' and keep: os.rename(fn, keep)
    else: (os.path.exists(fn) and os.remove(fn))
    return st, cl
cache = {}
for name, key, sv in mine:
    g = name.split(':')[0]
    if g not in cache: cache[g] = {nm: (field, pts) for nm, field, pts, vt in d1.sets_for(g)}
    field, pts = cache[g][name]; d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]
    fv = lambda k, wf=wf: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(k))
    r2 = sum(float(x.a + x.b * wf) ** 2 if hasattr(x, 'a') else float(x) ** 2 for x in pts[0])
    if sv < 2 * r2 * (1 - 1e-9):
        rec = {'set': name, 's': round(sv, 6), 'result': 'KUP', 'ratio': round(sv / (2 * r2), 6)}
        open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); continue
    if abs(sv - 2 * r2) <= 1e-9 * sv:   # 90 degrees: Lemma N (Borsuk/notes/p19_orthogonality.md) gives 5 colours for every non-obtuse subset
        rec = {'set': name, 's': round(sv, 6), 'result': 'ORTH', 'ratio': 1.0}
        open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); continue
    t0 = time.time(); k = 5
    # local graph with the compatibility matrix, pruned to vertices that can lie in a 6-critical compatible subset
    DA, DB = d1.sqd_block(X, 0, 1); kk = d1.keys_of(DA[0], DB[0]); vals = np.array([fv(int(t)) for t in kk]); tol = 1e-9 * max(1.0, abs(sv))
    Lx = np.flatnonzero(vals <= sv + tol); Yx = X[Lx]; m0 = len(Lx); EQ = np.zeros((m0, m0), bool); BAD = np.zeros((m0, m0), bool)
    for i0 in range(0, m0, 128):
        DA, DB = d1.sqd_block(Yx, i0, min(m0, i0 + 128)); K2 = d1.keys_of(DA, DB); F = np.vectorize(lambda t: fv(int(t)))(K2)
        EQ[i0:i0 + 128] = K2 == key; BAD[i0:i0 + 128] = F > sv + tol
    U0, V0 = [a.astype(np.int32) for a in np.nonzero(np.triu(EQ, 1))]
    import cegar as cg
    alive = cg.prune(m0, U0, V0, BAD); idx = np.flatnonzero(alive); loc = -np.ones(m0, int); loc[idx] = np.arange(len(idx))
    keep = alive[U0] & alive[V0]; U, V = loc[U0[keep]].astype(np.int32), loc[V0[keep]].astype(np.int32); m = len(idx)
    root0 = int(np.flatnonzero(Lx == 0)[0])
    if not alive[root0] or m == 0:
        rec = {'set': name, 's': round(sv, 6), 'L': m0, 'alive': m, 'result': 'SAT', 'why': 'pruned', 'ratio': round(sv / (2 * r2), 6), 'sec': round(time.time() - t0, 1)}
        open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); continue
    st, cl = sat5(m, U, V, min(TL, 60), keep=(_paths_os.environ.get('RIEMANN_PATH_88DFBB1F80', 'input-88dfbb1f80-%s-%d')) % (name.replace(':', '_'), int(sv * 1000)))
    extra = {}
    if st == 'TIME':   # lens split: a 6-critical compatible S ∋ x0 contains a neighbour y of x0 and lies in the lens of x0, y
        r0 = int(loc[root0]); nbs = sorted(set(V[U == r0].tolist()) | set(U[V == r0].tolist())); Bl = BAD[np.ix_(idx, idx)]
        res_l = {'SAT': 0, 'UNSAT': 0, 'TIME': 0}
        for yv in nbs:
            keepl = ~Bl[r0] & ~Bl[yv]; keepl[r0] = keepl[yv] = True; il = np.flatnonzero(keepl); ll = -np.ones(m, int); ll[il] = np.arange(len(il))
            e = keepl[U] & keepl[V]; Ul, Vl = ll[U[e]].astype(np.int32), ll[V[e]].astype(np.int32)
            al = cg.prune(len(il), Ul, Vl, Bl[np.ix_(il, il)])
            if not (al[ll[r0]] and al[ll[yv]]): res_l['SAT'] += 1; continue
            i2 = np.flatnonzero(al); l2 = -np.ones(len(il), int); l2[i2] = np.arange(len(i2)); e2 = al[Ul] & al[Vl]
            st_l, _ = sat5(len(i2), l2[Ul[e2]].astype(np.int32), l2[Vl[e2]].astype(np.int32), TL, keep=None)
            res_l[st_l if st_l in res_l else 'TIME'] += 1
            if st_l != 'SAT': break
        extra = {'lens': res_l, 'nbs': len(nbs)}
        st = 'SAT' if res_l['SAT'] == len(nbs) else ('LENS_UNSAT' if res_l['UNSAT'] else 'LENS_TIME')
    rec = {'set': name, 's': round(sv, 6), 'L': m0, 'alive': m, 'edges': len(U), 'clique': len(cl), 'result': st, 'ratio': round(sv / (2 * r2), 6), 'sec': round(time.time() - t0, 1), **extra}
    open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True)
