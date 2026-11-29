#!/usr/bin/env python3
"""Rigorous replay of a sampled constant-width support tree (dump of Borsuk/code/p16_cwtree.py, env CWT_DUMP).
Every node is rebuilt with certified data (rlib/cert4): support intervals use exact dyadic directions and rigorous outer bounds
lo >= max((1-R)|w|, |w| - h_N(-w)), hi <= min(R|w|, h_N(w)); witness balls are certified (T2); leaves are certified fans (T3) or
certified infeasibility (T4).  Where the sampled tree's step does not certify, a local rigorous search takes over (paths in lower case).
Usage: rreplay.py ROOT.json DUMP.jsonl OUT.jsonl WORKER NWORKERS [D0] [FALLBACK_BUDGET]"""
import numpy as np, sys, json, time, hashlib
sys.path.insert(0, 'Borsuk/code')
import rlib
from rlib import Iv, fup, fdn, dyad
root = rlib.load_root(sys.argv[1]); dump = {}
for l in open(sys.argv[2]):
    r_ = json.loads(l); dump[r_['path']] = r_
OUT = open(sys.argv[3], 'a'); W, NW = int(sys.argv[4]), int(sys.argv[5]); D0 = int(sys.argv[6]) if len(sys.argv) > 6 else 5
FB = int(sys.argv[7]) if len(sys.argv) > 7 else 40; MARGIN = 0.015; WMAX = 30; RU = root['R']
import os; DEBUG = os.environ.get('RR_DEBUG') == '1'; ONLY = os.environ.get('RR_ONLY')
def mine(path): return int(hashlib.md5(path[:D0].encode()).hexdigest(), 16) % NW == W
def ivj(ivals): return [[iv.w.tolist(), iv.lo, iv.hi] for iv in ivals]
stats = {'leaf': {}, 'nodes': 0, 'fail': 0}; t0 = time.time()
def emit(path, kind, ivals, **kw):
    if kind not in ('split', 'witness'): stats['leaf'][kind] = stats['leaf'].get(kind, 0) + 1
    OUT.write(json.dumps(dict(path=path, kind=kind, iv=ivj(ivals), **kw)) + '\n'); OUT.flush()
def build(path, ivals, wb, new_from):
    halves = rlib.node_halves(root, ivals); balls = root['balls'] + wb; wit = []
    for iv in ivals[new_from:]:
        w = rlib.witness(root, balls, halves, iv)
        if w == 'empty': return None, None, None, 'empty_witness'
        if w is None: continue
        c, r = w; nb = rlib.witness_balls(iv, c, r); wb = (wb + nb)[-WMAX:]; balls = root['balls'] + wb; wit.append([c.tolist(), r])
    return balls, halves, wb, wit
def split_children(path, ivals, wb, balls, halves, v, mid, low_tag='L', high_tag='H'):
    match = None
    for iv in ivals:
        if iv.w @ v > 0.999: match = (iv, 1)
        elif iv.w @ v < -0.999: match = (iv, -1)
    w = match[0].w if match else rlib.dyvec(v); sgn = match[1] if match else 1
    if sgn < 0: mid = 1.0 - mid
    mid = dyad(mid, 30); nwl, nwu = rlib.norm_bounds(w)
    hN, hNm = rlib.support_bounds(balls, halves, w)
    lo = max(fdn((1 - RU) * nwl * (1 - 1e-15)), fdn(nwl - hNm - 1e-15)); hi = min(fup(RU * nwu * (1 + 1e-15)), hN)
    for iv in ivals:
        if np.array_equal(iv.w, w): lo, hi = max(lo, iv.lo), min(hi, iv.hi)
    kids = []
    low, high = (path + low_tag, lo, mid), (path + high_tag, mid, hi)
    if sgn < 0: low, high = (path + low_tag, mid, hi), (path + high_tag, lo, mid)
    for p, a, b in (high, low):
        if a <= b: kids.append((p, ivals + [Iv(w, a, b)], wb, len(ivals)))
    return kids, (w, lo, hi, mid)
def fallback(path, ivals, wb, new_from, budget):
    rng = np.random.default_rng(int(hashlib.md5(path.encode()).hexdigest(), 16) % 2 ** 32); fanlib = []
    st = [(path, ivals, wb, new_from)]; n = 0
    while st:
        p, iv_, wb_, nf = st.pop(); n += 1
        if n > budget:
            for q in [(p, iv_, wb_, nf)] + st: emit(q[0], 'FAIL', q[1]); stats['fail'] += 1
            return
        balls, halves, wbn, wit = build(p, iv_, wb_, nf)
        if balls is None: emit(p, 'empty_witness', iv_); continue
        S = rlib.sample(balls, halves, 4000, RU, rng)
        if len(S) < 50 and rlib.is_empty(balls, halves): emit(p, 'empty_node', iv_); continue
        (f, z, kk), Ss, I, J = rlib.bestfan(S, rng, MARGIN, fanlib)
        if z is None and rlib.diam_lt1(root, balls, halves): emit(p, 'small_diam', iv_); continue
        if z is not None and f < 1 - MARGIN:
            res, jf = rlib.certify_fan(root, balls, halves, z)
            if res: emit(p, 'fan', iv_, **res); continue
        if kk < 0 or len(I) == 0: emit(p, 'FAIL', iv_); stats['fail'] += 1; continue
        a, b = Ss[I[kk]].astype(float), Ss[J[kk]].astype(float); v = (a - b) / np.linalg.norm(a - b)
        hN, hNm = rlib.support_bounds(balls, halves, rlib.dyvec(v))
        if DEBUG: print(json.dumps({'p': p[-6:], 'depth': len(p), 'f': round(f, 4), 'pair': [a.round(3).tolist(), b.round(3).tolist()], 'v': v.round(3).tolist(), 'pv': round(float(a @ v), 4), 'hN': round(hN, 4), '1-hNm': round(1 - hNm, 4), 'wit': [round(x[1], 3) for x in wit], 'nb': len(balls), 'nh': len(halves), 'ns': len(S)}), flush=True)
        kids, info = split_children(p, iv_, wbn, balls, halves, v, 0.5 * (max(1 - RU, 1 - hNm) + min(RU, hN)), 'l', 'h')
        emit(p, 'split', iv_, w=info[0].tolist(), lo=info[1], hi=info[2], mid=info[3], witness=wit)
        if not kids: emit(p, 'empty_interval', iv_)
        st += kids
stack = [('', list(root['init']), [], 0)]
if ONLY:
    src, pth = ONLY.split(':'); rr_ = [json.loads(l) for l in open(src)]; nd = [x for x in rr_ if x['path'] == pth][0]
    ivs = [Iv(w, lo, hi) for w, lo, hi in nd['iv']]; fallback(pth, ivs, [], 0, FB); print(json.dumps(stats)); sys.exit(0)
while stack:
    path, ivals, wb, nf = stack.pop()
    if len(path) >= D0 and not mine(path): continue
    stats['nodes'] += 1
    own = mine(path)   # nodes above depth D0 are rebuilt by every worker; only the owner records leaves there
    balls, halves, wbn, wit = build(path, ivals, wb, nf)
    if balls is None:
        if own: emit(path, 'empty_witness', ivals)
        continue
    rec = dump.get(path, {'act': 'missing'})
    if rec['act'] == 'split':
        kids, info = split_children(path, ivals, wbn, balls, halves, np.array(rec['v']), rec['mid'])
        if own: emit(path, 'split', ivals, w=info[0].tolist(), lo=info[1], hi=info[2], mid=info[3], witness=wit)
        if not kids and own: emit(path, 'empty_interval', ivals)
        stack += kids; continue
    if not own: continue
    if rec['act'] == 'fan':
        res, jf = rlib.certify_fan(root, balls, halves, np.array(rec['z']))
        if res: emit(path, 'fan', ivals, **res); continue
    if rec['act'] == 'small_diam' and rlib.diam_lt1(root, balls, halves): emit(path, 'small_diam', ivals); continue
    if rlib.is_empty(balls, halves): emit(path, 'empty_node', ivals); continue
    fallback(path, ivals, wbn, len(ivals), FB)
    if stats['nodes'] % 10 == 0: print(json.dumps({'nodes': stats['nodes'], 'leaves': stats['leaf'], 'fail': stats['fail'], 'open': len(stack), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': True, 'nodes': stats['nodes'], 'leaves': stats['leaf'], 'fail': stats['fail'], 'sec': round(time.time() - t0)}), flush=True)
