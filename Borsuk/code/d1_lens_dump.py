#!/usr/bin/env python3
"""Dump the lens graphs of a D1 threshold (x0, each neighbour y) after pruning, as edge lists, for long SAT runs.
Usage: d1_lens_dump.py SET S OUTPREFIX [ball]   (ball: dump the whole pruned ball around x0 as one graph; colouring it colours every lens)"""
import sys, json, os, numpy as np, time
sys.path.insert(0, 'Borsuk/code')
import d1
from cegar import has_clique
name, sv_t, pre = sys.argv[1], float(sys.argv[2]), sys.argv[3]
g = name.split(':')[0]
for nm, field, pts, vt in d1.sets_for(g):
    if nm == name: break
d1.set_field(field); X = d1.to_int(pts); wf = d1.WF[field]
DA, DB = d1.sqd_block(X, 0, 1); vals = DA[0] + DB[0] * wf
k0 = int(np.argmin(np.abs(vals - sv_t))); ka, kb = int(DA[0][k0]), int(DB[0][k0]); sv = float(vals[k0]); tol = 1e-9 * sv
L = np.flatnonzero(vals <= sv + tol); Y = X[L]; m = len(L); root = int(np.flatnonzero(L == 0)[0])
UU, VV = [], []; PB = np.zeros((m, (m + 7) // 8), np.uint8)
for i0 in range(0, m, 64):
    A, B = d1.sqd_block(Y, i0, min(m, i0 + 64)); F = A.astype(float) + B.astype(float) * wf; Eb = (A == ka) & (B == kb)
    ii, jj = np.nonzero(Eb); s_ = jj > ii + i0; UU.append(ii[s_] + i0); VV.append(jj[s_]); PB[i0:i0 + 64] = np.packbits(F > sv + tol, axis=1)
U = np.concatenate(UU).astype(np.int32); V = np.concatenate(VV).astype(np.int32)
adj = [[] for _ in range(m)]
for a, b in zip(U.tolist(), V.tolist()): adj[a].append(b); adj[b].append(a)
NB = [np.array(sorted(x), dtype=np.int64) for x in adj]
CV = [~np.array([np.unpackbits(PB[w], count=m)[NB[v]].astype(bool) for w in NB[v]]) if len(NB[v]) >= 5 else None for v in range(m)]
def prune(cands):
    alive = cands.copy(); q = list(np.flatnonzero(alive)); inq = alive.copy()
    while q:
        v = q.pop(); inq[v] = False
        if not alive[v]: continue
        sel = np.flatnonzero(alive[NB[v]]) if len(NB[v]) else []
        if not (len(sel) >= 5 and has_clique(CV[v][np.ix_(sel, sel)], list(range(len(sel))), 5)):
            alive[v] = False
            for w in NB[v]:
                if alive[w] and not inq[w]: q.append(int(w)); inq[w] = True
    return alive
a0 = prune(np.ones(m, bool)); br = np.unpackbits(PB[root], count=m).astype(bool)
out = []
if len(sys.argv) > 4 and sys.argv[4] == 'ball':
    al = a0 & ~br; al[root] = True; al = prune(al)
    idx = np.flatnonzero(al); loc = -np.ones(m, int); loc[idx] = np.arange(len(idx)); e = al[U] & al[V]
    y = next(int(w) for w in adj[root] if al[w])
    fn = '%s_ball.npz' % pre; np.savez_compressed(fn, idx=idx, U=loc[U[e]], V=loc[V[e]], root=loc[root], y=loc[y], L=L[idx])
    print(json.dumps({'set': name, 's': sv, 'm': m, 'ball': {'n': len(idx), 'edges': int(e.sum()), 'file': fn}})); sys.exit(0)
for y in sorted(set(adj[root])):
    if not a0[y]: continue
    keep = ~br & ~np.unpackbits(PB[y], count=m).astype(bool) & a0; keep[root] = keep[y] = True
    al = prune(keep)
    if not (al[root] and al[y]): continue
    idx = np.flatnonzero(al); loc = -np.ones(m, int); loc[idx] = np.arange(len(idx)); e = al[U] & al[V]
    fn = '%s_y%d.npz' % (pre, y); np.savez_compressed(fn, idx=idx, U=loc[U[e]], V=loc[V[e]], root=loc[root], y=loc[y], L=L[idx])
    out.append({'y': int(y), 'n': len(idx), 'edges': int(e.sum()), 'file': fn})
print(json.dumps({'set': name, 's': sv, 'm': m, 'lenses': out}))
