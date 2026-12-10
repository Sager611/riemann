#!/usr/bin/env python3
"""D1 hard thresholds, memory-lean subset CEGAR.  Question for (orbit P, squared distance s): is there S ⊂ P, x0 ∈ S,
all pairs at squared distance <= s, whose graph H_s[S] (pairs at exactly s) is not 5-colourable?  (Vertex-transitive P:
WLOG x0 ∈ S, so S ⊂ L_s = ball of radius sqrt(s) about x0.)  As cegar.py, but compatibility clauses are added lazily
(only violated pairs) and far pairs are recomputed from exact integer keys on demand.  UNSAT = no counterexample in P at s.
Usage: python d1_lean.py RESULTS.jsonl WORKER NWORKERS TL"""
import os as _paths_os
import sys, json, time, os
import numpy as np
from pysat.solvers import Solver
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
src, wk, nw, TL = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); ONLY = int(sys.argv[5]) if len(sys.argv) > 5 else -1
todo = []
for line in open(src):
    r = json.loads(line)
    for b in r.get('bad', []): todo.append((r['set'], b['key'], b['s']))
done = set()
for fn in [(_paths_os.environ.get('RIEMANN_PATH_A4DF059A85', 'input-a4df059a85.out'))] + ([] if ONLY >= 0 else [(_paths_os.environ.get('RIEMANN_PATH_BF7C2DF08F', 'input-bf7c2df08f-%d')) % i for i in range(nw)]):
    if os.path.exists(fn):
        for line in open(fn):
            try: r = json.loads(line)
            except Exception: continue
            if r.get('result') in ('UNSAT', 'CANDIDATE'): done.add((r['set'], round(r['s'], 4)))
todo = [t for t in sorted(todo) if (t[0], round(t[2], 4)) not in done]
if ONLY >= 0: todo = todo[ONLY:ONLY + 1]
else: todo = [t for i, t in enumerate(todo) if i % nw == wk]
out = open((_paths_os.environ.get('RIEMANN_PATH_BF7C2DF08F', 'input-bf7c2df08f-%d')) % wk, 'a')
cache = {}
def orbit(name):
    if name in cache: return cache[name]
    g = name.split(':')[0]
    for nm, field, pts, vt in d1.sets_for(g):
        if nm == name:
            d1.set_field(field); X = d1.to_int(pts); cache.clear(); cache[name] = (field, X); return cache[name]
for name, key, sv in todo:
    field, X = orbit(name); d1.set_field(field); wf = d1.WF[field]; t0 = time.time()
    fv = lambda k: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(int(k)))
    DA, DB = d1.sqd_block(X, 0, 1); k0 = d1.keys_of(DA[0], DB[0]); tol = 1e-9 * max(1, abs(sv))
    v0 = np.array([fv(int(t)) for t in k0]); L = np.flatnonzero(v0 <= sv + tol); Y = X[L]; m = len(L); root = int(np.flatnonzero(L == 0)[0])
    # exact local data: H edges and far (BAD) adjacency as sorted neighbour lists (int32)
    UU, VV, BADL = [], [], [[] for _ in range(m)]
    keyvals = {}
    for i0 in range(0, m, 64):
        DA, DB = d1.sqd_block(Y, i0, min(m, i0 + 64)); K = d1.keys_of(DA, DB)
        uk = np.unique(K)
        for k in uk:
            if int(k) not in keyvals: keyvals[int(k)] = fv(int(k))
        F = np.vectorize(lambda t: keyvals[int(t)])(K)
        ii, jj = np.nonzero(K == key); s_ = (ii + i0) < jj; UU.append(ii[s_] + i0); VV.append(jj[s_])
        bi, bj = np.nonzero(F > sv + tol)
        for a, b in zip((bi + i0).tolist(), bj.tolist()):
            if a != b: BADL[a].append(b)
    U = np.concatenate(UU).astype(np.int32); V = np.concatenate(VV).astype(np.int32)
    BADS = [set(x) for x in BADL]; del BADL
    # pruning: a vertex of a 6-critical H[S] has >= 5 H-neighbours in S (pairwise compatible); iterate degree pruning
    alive = np.ones(m, bool); adj = [[] for _ in range(m)]
    for a, b in zip(U.tolist(), V.tolist()):
        if b not in BADS[a]: adj[a].append(b); adj[b].append(a)
    ch = True
    while ch:
        ch = False
        for v in range(m):
            if alive[v] and sum(alive[w] and (root not in BADS[w]) for w in adj[v]) < 5: alive[v] = False; ch = True
    if not alive[root]:
        rec = {'set': name, 's': sv, 'L': m, 'result': 'UNSAT', 'info': 'root pruned', 'sec': round(time.time() - t0, 1)}
        print(json.dumps(rec), flush=True); out.write(json.dumps(rec) + '\n'); out.flush(); continue
    A = Solver(name='cd153'); A.add_clause([root + 1])
    for v in range(m):
        if not alive[v] or v in BADS[root]: A.add_clause([-(v + 1)])
    nbad = sum(len(x) for x in BADS) // 2; eager = nbad <= 2_500_000
    if eager:
        for a in range(m):
            if alive[a]:
                for b in BADS[a]:
                    if b > a and alive[b]: A.add_clause([-(a + 1), -(b + 1)])
    nxt = m + 1; it = 0; res = None; nbadcl = 0
    def block(c):
        global nxt
        mono = np.flatnonzero(c[U] == c[V]); cl = []
        for e in mono:
            y = nxt; nxt += 1; A.add_clause([-y, int(U[e]) + 1]); A.add_clause([-y, int(V[e]) + 1]); cl.append(y)
        A.add_clause(cl)
    c0, _ = colour_tabu(m, U, V, 5, iters=300000, seed=1); block(c0)
    while True:
        it += 1
        if time.time() - t0 > TL: res = ('TIMEOUT', it); break
        if not A.solve(): res = ('UNSAT', it); break
        mod = A.get_model(); S0 = [v for v in range(m) if mod[v] > 0]
        viol = [] if eager else [(a, b) for i, a in enumerate(S0) for b in S0[i + 1:] if b in BADS[a]]
        if viol:
            for a, b in viol[:2000]: A.add_clause([-(a + 1), -(b + 1)]); nbadcl += 1
            continue
        inS = np.zeros(m, bool); inS[S0] = True
        for v in np.random.default_rng(it).permutation(m):
            if not inS[v] and alive[v] and BADS[v].isdisjoint(np.flatnonzero(inS).tolist()): inS[v] = True
        S = np.flatnonzero(inS); sl = -np.ones(m, int); sl[S] = np.arange(len(S))
        se = inS[U] & inS[V]; Us, Vs = sl[U[se]].astype(np.int32), sl[V[se]].astype(np.int32)
        cs = None
        for sd in range(1, 5):
            c_, conf = colour_tabu(len(S), Us, Vs, 5, iters=300000 * sd, seed=sd)
            if conf == 0: cs = c_; break
        if cs is None:
            with Solver(name='cd153') as B:
                for v in range(len(S)): B.add_clause([5 * v + c + 1 for c in range(5)])
                for a, b in zip(Us.tolist(), Vs.tolist()):
                    for c in range(5): B.add_clause([-(5 * a + c + 1), -(5 * b + c + 1)])
                if B.solve():
                    md = B.get_model(); cs = np.array([next(c for c in range(5) if md[5 * v + c] > 0) for v in range(len(S))])
                else: res = ('CANDIDATE', [int(L[v]) for v in S]); break
        init = np.random.default_rng(it).integers(0, 5, m); init[S] = cs
        c_, conf = colour_tabu(m, U, V, 5, iters=200000, seed=it, init=init, frozen=inS.astype(np.int32))
        assert (c_[S] == cs).all(); block(c_)
    rec = {'set': name, 's': sv, 'L': m, 'alive': int(alive.sum()), 'result': res[0], 'info': res[1] if res[0] != 'CANDIDATE' else None, 'iters': it, 'badclauses': nbadcl, 'eager': eager, 'nbad': nbad, 'sec': round(time.time() - t0, 1)}
    if res[0] == 'CANDIDATE': rec['S'] = res[1]
    print(json.dumps(rec), flush=True); out.write(json.dumps(rec) + '\n'); out.flush()
