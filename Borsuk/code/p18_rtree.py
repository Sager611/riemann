#!/usr/bin/env python3
"""P18 rigorous pin tree for one root body (constant-width K ⊂ root, frame intervals in root['init']).
Node = root ∩ frame slabs ∩ witness balls B(c, 1 + r) (K contains a point of a set enclosed by B(c, r)).
At a node: choose a fan F (sampled); for each cone j certify with cert4 'Z' the directions u where the width of N_j = N ∩ C_j
may reach 1 (bad patches).  No bad patch: leaf (F splits every K of the node; T3).  Else every K on which F fails has a diametral
pair (x, y), x - y = u, in one cone, u in a bad patch; patches are grouped into cells (u0, t); in a cell
<x, u0> >= |u0| cos t - h_{N_j}(-u0) and <y, -u0> >= |u0| cos t - h_{N_j}(u0); the certified enclosing balls of these two caps
are the child's new witnesses (K ∋ x, y).  The children and the leaf 'F works' cover the node.
Usage: p18_rtree.py ROOT.json OUT.jsonl BUDGET SEED [WORKER NWORKERS D0]"""
import numpy as np, sys, json, time, hashlib, math, os
sys.path.insert(0, 'Borsuk/code')
import rlib
from rlib import fup, fdn, dyad
from fractions import Fraction as Fr
root = rlib.load_root(sys.argv[1]); OUT = open(sys.argv[2], 'a'); BUDGET = int(sys.argv[3]); seed = int(sys.argv[4])
W, NW, D0 = (int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 1, 99)
SMIN = float(os.environ.get('P18_SMIN', 1 / 256)); TAU = float(os.environ.get('P18_TAU', 0.06)); MAXB = int(os.environ.get('P18_MAXB', 400000))
MAXBAD = int(os.environ.get('P18_MAXBAD', 200000)); MARGIN = 0.015; RU = root['R']; NS = 5000
halves0 = rlib.node_halves(root, root['init'])
rng = np.random.default_rng(seed); fanlib = []
def mine(nid): return nid.count('.') < D0 or int(hashlib.md5('.'.join(nid.split('.')[:D0 + 1]).encode()).hexdigest(), 16) % NW == W
def body(pins): return list(root['balls']) + [(np.array(c), rlib.rad2_up(Fr(1) + Fr(r))) for c, r in pins], list(halves0)
def emit(**kw): OUT.write(json.dumps(kw) + '\n'); OUT.flush()
def enclose(balls, halves, maxb=60000):
    res = rlib.cert([(balls, halves)], ['E 0', 'C 0'])
    if not res: return None
    if res[0][0] == '1': return 'empty'
    if res[1][0] == 'nan': return None
    c = np.array([dyad(float(x), 40) for x in res[1]])
    for tol in (0.003, 0.01):
        r2 = rlib.cert([(balls, halves), ([(c, 0.0)], [])], ['M 0 1 %r %r %d' % (tol, 2 * RU + 2, maxb)])
        if r2 and r2[0][0] == '1': return c, max(float(r2[0][1]), 0.0)
    return None
def zone(balls, halves):
    res = rlib.cert([(balls, halves)], ['Z 0 0 1.0 %r %d %r %d' % (RU, MAXB, SMIN, MAXBAD)])
    if not res: return None, None
    ok, nbad, worst = res[0][0] == '1', int(res[0][1]), float(res[0][2])
    if not ok: return None, worst
    P = [(np.array([float(x) for x in l[:4]]), float(l[4]), int(l[5]), float(l[6])) for l in res[1:1 + nbad]]
    return P, worst
def group(P):
    U = np.array([v / np.linalg.norm(v) for v, s, ax, b in P]); A = np.array([math.asin(min(1.0, math.sqrt(3) * s * 1.0001)) for v, s, ax, b in P])
    order = np.argsort([-b for v, s, ax, b in P]); free = np.ones(len(P), bool); cells = []
    for i in order:
        if not free[i]: continue
        m = free & (U @ U[i] >= math.cos(TAU)); idx = np.flatnonzero(m); free[idx] = False
        u0 = U[idx].sum(0); u0 /= np.linalg.norm(u0)
        t = max(math.acos(min(1.0, float(U[k] @ u0))) + A[k] for k in idx) * 1.0001 + 1e-7
        cells.append((u0, t, len(idx)))
    return cells
def caps(balls, halves, u0, t):
    """the two caps containing x and y of a bad pair x - y = lam u, lam >= 1, angle(u, u0) <= t"""
    w = rlib.dyvec(u0); nl, nu = rlib.norm_bounds(w); ct = fdn(Fr(math.cos(min(t + 1e-8, math.pi))) - Fr(1e-15))
    sp, sm = rlib.support_bounds(balls, halves, w)
    Lx = fdn(Fr(nl) * Fr(ct) - Fr(sm)) if ct > 0 else -1e9; Ly = fdn(Fr(nl) * Fr(ct) - Fr(sp)) if ct > 0 else -1e9
    X = (balls, halves + [(-w, -Lx)]); Y = (balls, halves + [(w, -Ly)])
    return X, Y, w
t0 = time.time(); stack = [('0', [])]; nodes = 0; stat = {}
# frame witnesses at the root
b0, h0 = body([])
for iv in root['init']:
    wv = rlib.witness(root, b0, h0, iv)
    if isinstance(wv, tuple): stack[0][1].append((wv[0].tolist(), wv[1])); b0, h0 = body(stack[0][1])
while stack and nodes < BUDGET:
    nid, pins = stack.pop()
    if not mine(nid): continue
    nodes += 1; own = nid.count('.') >= D0 or W == 0
    balls, halves = body(pins)
    if rlib.is_empty(balls, halves):
        if own: emit(id=nid, kind='empty', pins=pins); stat['empty'] = stat.get('empty', 0) + 1
        continue
    S = rlib.sample(balls, halves, NS, RU, rng)
    if pins: S = np.concatenate([S, np.array([c for c, r in pins], np.float32)])
    (f, z, kk), Ss, I, J = rlib.bestfan(S, rng, MARGIN, fanlib, lo=0.97)
    if z is None:
        if rlib.diam_lt1(root, balls, halves):
            if own: emit(id=nid, kind='small_diam', pins=pins); stat['small_diam'] = stat.get('small_diam', 0) + 1
            continue
        z = fanlib[0] if fanlib else np.r_[np.zeros(6), np.zeros(4)]
    pieces, E, cc = rlib.fan_pieces(z); cells = []; fail = None; worsts = []
    npat = []
    for j in range(5):
        Pj, worst = zone(balls, halves + pieces[j]); worsts.append(worst)
        if Pj is None: fail = j; break
        npat.append(len(Pj))
        if Pj: cells += [(j,) + c for c in group(Pj)]
    print(json.dumps({'id': nid, 'patches': npat, 'cells': len(cells), 'worst': worsts}), flush=True)
    if fail is not None:
        if own: emit(id=nid, kind='FAIL', why='zone', cone=fail, worst=worsts[-1], f=f, pins=pins); stat['FAIL'] = stat.get('FAIL', 0) + 1
        continue
    if not cells:
        if own: emit(id=nid, kind='fan', E=E.tolist(), c=cc.tolist(), pins=pins, f=f); stat['fan'] = stat.get('fan', 0) + 1
        continue
    kids = []; rec = []
    for k, (j, u0, t, npatch) in enumerate(cells):
        X, Y, w = caps(balls, halves + pieces[j], u0, t)
        ex, ey = enclose(*X), enclose(*Y)
        if ex == 'empty' or ey == 'empty': rec.append([j, w.tolist(), t, 'empty']); continue
        if ex is None or ey is None: rec.append([j, w.tolist(), t, 'noenc']); kids = None; break
        rec.append([j, w.tolist(), t, [ex[0].tolist(), ex[1]], [ey[0].tolist(), ey[1]]])
        kids.append((nid + '.' + str(k), pins + [(ex[0].tolist(), ex[1]), (ey[0].tolist(), ey[1])]))
    if kids is None:
        if own: emit(id=nid, kind='FAIL', why='enclose', pins=pins, cells=rec); stat['FAIL'] = stat.get('FAIL', 0) + 1
        continue
    if own: emit(id=nid, kind='split', E=E.tolist(), c=cc.tolist(), pins=pins, cells=rec, f=f, worst=worsts); stat['split'] = stat.get('split', 0) + 1
    stack += kids
    print(json.dumps({'nodes': nodes, 'stat': stat, 'open': len(stack), 'id': nid, 'f': round(f, 4), 'ncell': len(cells), 'radii': [round(p[1], 3) for p in kids[0][1][-2:]] if kids else [], 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack, 'nodes': nodes, 'stat': stat, 'open': len(stack), 'sec': round(time.time() - t0)}), flush=True)
