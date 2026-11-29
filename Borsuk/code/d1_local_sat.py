#!/usr/bin/env python3
"""D1 local graphs by SAT: 5-colour H_s[L_s] (pairs of L_s at squared distance exactly s, L_s = ball of radius sqrt(s) around x0)
for the open 'hard' thresholds of d1v2 (tabu failed).  SAT => no subset of the orbit with diameter sqrt(s) is a counterexample
(its diameter graph is an induced subgraph).  Thresholds with s < 2 r^2 are skipped (Kupavskii, arXiv:1306.3910 Thm 2: subsets of
a 3-sphere of radius > 1/sqrt 2 times the diameter have 4-colourable diameter graphs).  Symmetry breaking: a greedy clique gets
colours 0, 1, ...  Usage: d1_local_sat.py WORKER NWORKERS TL"""
import sys, json, time, os, subprocess, tempfile
import numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1, d1v2
W, NW, TL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
OUT = 'Borsuk/.scratch/d1_local_sat.jsonl'
res = [json.loads(l) for l in open('Borsuk/.scratch/d1v2_results.jsonl')]
done = set()
for fn in ('Borsuk/.scratch/d10_cegar.out', 'Borsuk/.scratch/d1_one.jsonl', OUT):
    if not os.path.exists(fn): continue
    for line in open(fn):
        try: r = json.loads(line)
        except Exception: continue
        if r.get('result') in ('UNSAT', 'SAT', 'KUP', 'ORTH'): done.add((r['set'], round(r['s'], 4)))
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
    t0 = time.time(); m, U, V = d1v2.local_graph(X, key, fv); k = 5
    cl = greedy_clique(m, U, V)
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir='/tmp'); os.close(fd)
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
        p = subprocess.run(['Borsuk/.scratch/tools/kissat/build/kissat', '-q', fn], capture_output=True, text=True, timeout=TL); rc = p.returncode
    except subprocess.TimeoutExpired:
        rc = -1
    st = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc)
    if st == 'UNSAT':   # keep the CNF for DRAT
        os.rename(fn, 'Borsuk/.scratch/d1_unsat_%s_%d.cnf' % (name.replace(':', '_'), int(sv * 1000)))
    else:
        (os.path.exists(fn) and os.remove(fn))
    rec = {'set': name, 's': round(sv, 6), 'L': m, 'edges': len(U), 'clique': len(cl), 'result': st, 'ratio': round(sv / (2 * r2), 6), 'sec': round(time.time() - t0, 1)}
    open(OUT, 'a').write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True)
