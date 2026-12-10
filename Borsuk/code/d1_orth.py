#!/usr/bin/env python3
"""D1 at the 90-degree threshold s = 2 r^2 of an orbit (diameter graph = orthogonality graph of a non-obtuse set).
Lemma T: if a non-obtuse S ⊂ R^4 contains pairwise orthogonal a, b, c, let d ⟂ a, b, c and write x = αa + βb + γc + δd
(α, β, γ >= 0).  x ⟂ y forces δ_x δ_y <= 0, so {δ > 0} and {δ < 0} are independent, and {δ = 0} lies in the positive orthant of
a, b, c where x ⟂ y iff supports are disjoint (colour by min support, 3 colours): a proper 5-colouring.  So a 6-critical
non-obtuse S is triangle-free: the proposer gets one clause per triangle of H_s, and every vertex of S has >= 5 neighbours in S,
pairwise at angle < 90 (compatible and non-orthogonal).
CEGAR as in cegar.py (proposer = SAT over subsets with x0, no obtuse pair, no K4; refuter = tabu, kissat on failure).
Usage: d1_orth.py SET S TL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import sys, json, time, os, subprocess, tempfile
import numpy as np
from pysat.solvers import Solver
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
import cegar as cg
name, sv_target, TL = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
g = name.split(':')[0]
for nm, field, pts, vt in d1.sets_for(g):
    if nm == name: break
d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]
fv = lambda k: (lambda ab: ab[0] + ab[1] * wf)(d1.unkey(k))
DA, DB = d1.sqd_block(X, 0, 1); kk = d1.keys_of(DA[0], DB[0]); vals = np.array([fv(int(t)) for t in kk])
key = int(kk[np.argmin(np.abs(vals - sv_target))]); sv = fv(key); tol = 1e-9 * max(1.0, abs(sv))
L = np.flatnonzero(vals <= sv + tol); Y = X[L]; m = len(L)
EQ = np.zeros((m, m), bool); BAD = np.zeros((m, m), bool)
for i0 in range(0, m, 128):
    DA, DB = d1.sqd_block(Y, i0, min(m, i0 + 128)); K2 = d1.keys_of(DA, DB)
    F = np.vectorize(lambda t: fv(int(t)))(K2)
    EQ[i0:i0 + 128] = K2 == key; BAD[i0:i0 + 128] = F > sv + tol
U, V = [a.astype(np.int32) for a in np.nonzero(np.triu(EQ, 1))]
root = int(np.flatnonzero(L == 0)[0])
print(json.dumps({'set': name, 's': sv, 'L': m, 'edges': len(U), 'bad_pairs': int(BAD.sum() // 2)}), flush=True)
def prune_tf(m, U, V, BAD, EQ):
    alive = np.ones(m, bool); adj = [[] for _ in range(m)]
    for a, b in zip(U.tolist(), V.tolist()):
        if not BAD[a, b]: adj[a].append(b); adj[b].append(a)
    C = ~BAD & ~EQ
    changed = True
    while changed:
        changed = False
        for v in range(m):
            if not alive[v]: continue
            nb = [w for w in adj[v] if alive[w]]
            if len(nb) < 5 or not cg.has_clique(C, nb, 5): alive[v] = False; changed = True
    return alive
alive = prune_tf(m, U, V, BAD, EQ)
print(json.dumps({'alive': int(alive.sum()), 'root_alive': bool(alive[root])}), flush=True)
idx = np.flatnonzero(alive); loc = -np.ones(m, int); loc[idx] = np.arange(len(idx))
keep = alive[U] & alive[V]; U, V = loc[U[keep]].astype(np.int32), loc[V[keep]].astype(np.int32)
BAD = BAD[np.ix_(idx, idx)]; EQ = EQ[np.ix_(idx, idx)]; m = len(idx); r0 = int(loc[root])
if not alive[root]: print(json.dumps({'result': 'UNSAT', 'why': 'root pruned'}), flush=True); sys.exit(0)
# triangles of H_s
nbr = [np.flatnonzero(EQ[v]) for v in range(m)]; K4 = []
for a in range(m):
    for b in nbr[a][nbr[a] > a]:
        cab = np.intersect1d(nbr[a], nbr[b]); cab = cab[cab > b]
        for c in cab: K4.append((a, int(b), int(c)))
print(json.dumps({'triangles': len(K4)}), flush=True)
A = Solver(name='cd153'); A.add_clause([r0 + 1])
bi, bj = np.nonzero(np.triu(BAD, 1))
for a, b in zip(bi.tolist(), bj.tolist()): A.add_clause([-(a + 1), -(b + 1)])
for q in K4: A.add_clause([-(x + 1) for x in q])
nxt = m + 1; t0 = time.time(); it = 0
def block(c):
    global nxt
    cl = []
    for e in np.flatnonzero(c[U] == c[V]):
        y = nxt; nxt += 1; A.add_clause([-y, int(U[e]) + 1]); A.add_clause([-y, int(V[e]) + 1]); cl.append(y)
    A.add_clause(cl); return len(cl)
def kissat5(n, Us, Vs, tl=1800):
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd); k = 5
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (k * n, n + k * len(Us) + (2 if len(Us) else 0)))
        base = (k * np.arange(n))[:, None] + np.arange(1, k + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(n, np.int64)], fmt='%d')
        for c in range(k): np.savetxt(f, np.c_[-(k * Us.astype(np.int64) + c + 1), -(k * Vs.astype(np.int64) + c + 1), np.zeros(len(Us), np.int64)], fmt='%d')
        if len(Us): f.write('%d 0\n%d 0\n' % (k * int(Us[0]) + 1, k * int(Vs[0]) + 2))
    try: p = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=tl); rc = p.returncode; out = p.stdout
    except subprocess.TimeoutExpired: rc = -1; out = ''
    if rc == 20: os.rename(fn, (_paths_os.environ.get('RIEMANN_PATH_83F1DB0508', 'input-83f1db0508-%d')) % int(time.time()))
    else: (os.path.exists(fn) and os.remove(fn))
    if rc != 10: return rc, None
    col = np.full(n, -1)
    for l in out.split('\n'):
        if l.startswith('v'):
            for t in l[1:].split():
                t = int(t)
                if t > 0: col[(t - 1) // k] = (t - 1) % k
    return 10, col
c0, _ = colour_tabu(m, U, V, 5, iters=300000, seed=1); block(c0)
compat = ~BAD; sizes = []
while True:
    it += 1
    if time.time() - t0 > TL: print(json.dumps({'result': 'TIMEOUT', 'it': it, 'sizes': sizes[-5:]}), flush=True); break
    if not A.solve(): print(json.dumps({'result': 'UNSAT', 'it': it, 'm': m, 'K4': len(K4), 'sec': round(time.time() - t0)}), flush=True); break
    mod = A.get_model(); inS = np.array([mod[v] > 0 for v in range(m)])
    S = np.flatnonzero(inS)
    # greedy maximal extension respecting compatibility and K4-freeness (cheap check: skip if it closes a K4)
    for v in np.random.default_rng(it).permutation(m):
        if inS[v] or not compat[v, inS].all(): continue
        nS = np.flatnonzero(inS & EQ[v])
        if len(nS) >= 2 and EQ[np.ix_(nS, nS)].any(): continue
        inS[v] = True
    S = np.flatnonzero(inS); sizes.append(len(S)); sl = -np.ones(m, int); sl[S] = np.arange(len(S))
    se = inS[U] & inS[V]; Us, Vs = sl[U[se]].astype(np.int32), sl[V[se]].astype(np.int32)
    cs = None
    for sd in range(1, 4):
        c_, conf = colour_tabu(len(S), Us, Vs, 5, iters=300000 * sd, seed=sd)
        if conf == 0: cs = c_; break
    if cs is None:
        rc, cs = kissat5(len(S), Us, Vs)
        if rc == 20:
            print(json.dumps({'result': 'CANDIDATE', 'S': [int(L[idx[v]]) for v in S], 'it': it}), flush=True); break
        if cs is None: print(json.dumps({'result': 'UNKNOWN', 'it': it, 'rc': rc}), flush=True); break
    init = np.random.default_rng(it).integers(0, 5, m); init[S] = cs
    c_, conf = colour_tabu(m, U, V, 5, iters=200000, seed=it, init=init, frozen=inS.astype(np.int32))
    nb_ = block(c_)
    if it % 20 == 0: print(json.dumps({'it': it, 'S': len(S), 'block': nb_, 'sec': round(time.time() - t0)}), flush=True)
