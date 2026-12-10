#!/usr/bin/env python3
"""Rigorous constant-width support tree for ONE outer body (P16): every leaf is certified by cert3 (interval arithmetic).

Soundness. K has constant width 1 and lies in the root body Omega.  A node fixes intervals h_K(v) ∈ [lo, hi] for rational unit
vectors v; then K ⊂ {lo - 1 <= <x,v> <= hi} and K contains x(v) ∈ T_v := N ∩ {lo <= <x,v> <= hi} ∩ (N + v) and x(v) - v, so
K ⊂ B(c, 1 + r) ∩ B(c - v, 1 + r) whenever T_v ⊂ B(c, r) (r certified by cert3).  Children split [lo, hi] at a dyadic midpoint.
A leaf is (a) a fan (dyadic apex and directions) whose 5 closed cones cut N into pieces of certified diameter < 1, or
(b) infeasible: some T_v certified empty, or diam N certified < 1 (K has diameter 1).
Usage: python rtree.py ROOT.json OUT.jsonl BUDGET SEED"""
import os as _paths_os
import numpy as np, sys, json, time, subprocess, os, ctypes
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/code')
from p6_survey import d2
from p6_cones import rot, SIMP
root = json.load(open(sys.argv[1])); OUT = sys.argv[2]; BUDGET = int(sys.argv[3]); seed = int(sys.argv[4]); rng = np.random.default_rng(seed)
BALLS = [(np.array(c, float), float(r2)) for c, r2 in root['balls']]          # exact doubles
HALVES = [(np.array(a, float), float(b)) for a, b in root['halves']]          # a.x <= b
R = float(np.sqrt(BALLS[0][1])) * (1 + 1e-12); RU = float(root.get('R', R))
INIT = [(np.array(v, float), float(lo), float(hi)) for v, lo, hi in root.get('init', [])]
WMAX = int(os.environ.get('RT_WMAX', '24')); CERT = os.environ.get('RT_CERT', (_paths_os.environ.get('RIEMANN_PATH_F3E49FEF76', 'input-f3e49fef76'))); NDUMP = [0]; MARGIN = float(os.environ.get('RT_MARGIN', '0.025')); MAXB = int(os.environ.get('RT_MAXB', '150000'))
def dy(x, k=40): return float(Fr(round(x * 2 ** k), 2 ** k))
def dyup(x, k=40): return float(Fr(int(np.ceil(x * 2 ** k)), 2 ** k))
def dydn(x, k=40): return float(Fr(int(np.floor(x * 2 ** k)), 2 ** k))
def rat_unit(w):
    """rational unit vector near w (inverse stereographic projection of a dyadic point)"""
    w = w / np.linalg.norm(w); sgn = 1.0
    if w[3] > 0.999: w = -w; sgn = -1.0
    p = w[:3] / (1 - w[3]); p = np.round(p * 1024) / 1024; q = (p * p).sum()
    v = np.r_[2 * p, q - 1] / (q + 1); return sgn * v
def body_text(balls, halves):
    s = '%d %d\n' % (len(balls), len(halves))
    for c, r2 in balls: s += '%r %r %r %r %r\n' % (float(c[0]), float(c[1]), float(c[2]), float(c[3]), float(r2))
    for a, b in halves: s += '%r %r %r %r %r\n' % (float(a[0]), float(a[1]), float(a[2]), float(a[3]), float(b))
    return s
def cert(bodies, queries):
    txt = '%d\n' % len(bodies) + ''.join(body_text(*b) for b in bodies) + '%d\n' % len(queries) + ''.join(q + '\n' for q in queries)
    r = subprocess.run([CERT], input=txt, capture_output=True, text=True, timeout=7200)
    return [l.split() for l in r.stdout.strip().splitlines()]
def slabs(ivals):
    out = []
    for v, lo, hi in ivals: out.append((v, hi)); out.append((-v, -(lo - 1.0)))   # lo - 1 <= <x,v> <= hi
    return out
# ---------- sampling (heuristics only) ----------
def inside(X, balls, halves):
    o = np.ones(len(X), bool)
    for c, r2 in balls: o &= ((X - c) ** 2).sum(1) <= r2
    for a, b in halves: o &= X @ a <= b
    return o
def sample(balls, halves, N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for c, r2 in balls:
        dc = d @ c; s_ = np.minimum(s_, dc + np.sqrt(np.maximum(dc * dc - c @ c + r2, 0)))
    for a, b in halves:
        da = d @ a; p_ = da > 1e-12; s_[p_] = np.minimum(s_[p_], b / da[p_])
    B = d * s_[:, None] * (1 - 1e-9); B = B[inside(B, balls, halves)]
    X = rng.uniform(-1, 1, (8 * N, 4)) * R; X = X[inside(X, balls, halves)][:N // 4]
    return np.concatenate([B, X]).astype(np.float32)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
fanlib = [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(6)]
def bestfan(S, lo=0.85):
    S = np.ascontiguousarray(S); n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(dd[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        kk = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return (float(DD[kk]), int(kk)) if kk >= 0 else (lo, -1)
    best = (9, None, -1)
    for z in fanlib:
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - MARGIN: return best, S, I, J
    for z0 in [best[1]] + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(2)]:
        z = z0.copy(); f, kk = phi(z); sig = np.r_[np.full(6, 0.25), np.full(4, 0.03)]
        for it in range(250):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q)[0] for q in Z]; o_ = int(np.argmin(fs))
            if fs[o_] < f: z, f = Z[o_], fs[o_]
            else: sig *= 0.94
            if sig[0] < 1e-3 or f < 1 - MARGIN - 0.005: break
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - MARGIN: fanlib.append(z); break
    return best, S, I, J
# ---------- rigorous node construction ----------
def node_body(ivals, wb_parent, new_from):
    """balls, halves of N_eff (root ∩ slabs ∩ witness balls), or None if a witness set is certified empty.
    Witness balls of the parent (valid for the child, a sub-case) are kept; intervals ivals[new_from:] get new witnesses."""
    halves = HALVES + slabs(ivals); wb = list(wb_parent)
    for rnd in range(2):
        balls = BALLS + wb; new = []
        for v, lo, hi in ivals[new_from:]:
            # T = N ∩ {lo <= <x,v> <= hi} ∩ (N + v)
            Th = halves + [(-v, -lo), (v, hi)] + [(a, b + float(a @ v)) for a, b in HALVES]
            Tb = balls + [(c + v, r2) for c, r2 in BALLS]           # x - v ∈ root body (superset of N + v)
            S = sample(Tb, Th, 600)
            if len(S) == 0:   # thin slice: sample points with <x,v> uniform in [lo, hi] and random tangential part
                Z = rng.normal(size=(20000, 4)); Z -= np.outer(Z @ v, v); Z /= np.linalg.norm(Z, axis=1, keepdims=True)
                Z *= (rng.random(20000) ** 0.25 * R)[:, None]; Z += np.outer(rng.uniform(lo, hi, 20000), v)
                S = Z[inside(Z, Tb, Th)]
                if len(S) == 0: S = Z[inside(Z, Tb, Th + [])][:0]
            if len(S) == 0:
                res = cert([(Tb, Th)], ['E 0'])
                if res and res[0][0] == '1': return None          # certified empty: no K in this node
                continue                                           # possibly non-empty but not sampled: skip this witness (sound)
            c = np.array([dy(x) for x in (S.min(0) + S.max(0)) / 2])
            dms = float(np.sqrt(((S - c) ** 2).sum(1).max()))
            r = None
            for tgt in (dms + 0.01, dms + 0.05, 2.0):
                res = cert([(Tb, Th), ([(c, 0.0)], [])], ['D 0 1 %r %r 30000' % (float(tgt), float(2 * RU))])
                if res and res[0][0] == '1': r = float(res[0][1]) if float(res[0][1]) > 0 else 0.0; break
            if r is None: continue                                   # no certified enclosure: skip this witness (sound)
            rr2 = dyup((1 + r) ** 2 * (1 + 1e-12))
            new.append((c, rr2)); new.append((c - v, rr2))
        wb = list(wb_parent) + new
        wb = wb[-WMAX:]                                             # keep the most recent witness balls (any subset is valid)
    return BALLS + wb, halves, wb
def cone_halves(z):
    E = SIMP @ rot(z[:6]).T; E = np.array([[dy(x, 20) for x in e] for e in E]); c = np.array([dy(x, 20) for x in z[6:]])
    out = []
    for j in range(5):
        hs = []
        for k in range(5):
            if k == j: continue
            a = E[k] - E[j]; hs.append((a, float(Fr(float(c @ a)).limit_denominator(2 ** 41)) if False else float(np.dot(c, a))))
        out.append(hs)
    return out, E, c
t0 = time.time(); fout = open(OUT, 'a'); nodes = leaves = infeas = unknown = 0
stack = [(INIT, 0, [], 0)]
while stack and nodes < BUDGET:
    ivals, depth, wbp, nf = stack.pop(); nodes += 1
    nb = node_body(ivals, wbp, nf)
    if nb is None: infeas += 1; leaves += 1; fout.write(json.dumps({'leaf': 'empty_witness', 'iv': [[v.tolist(), lo, hi] for v, lo, hi in ivals]}) + '\n'); continue
    if nb == 'unknown': unknown += 1; fout.write(json.dumps({'leaf': 'UNKNOWN', 'iv': [[v.tolist(), lo, hi] for v, lo, hi in ivals]}) + '\n'); continue
    balls, halves, wbn = nb
    S = sample(balls, halves, 4000)
    if len(S) < 30:
        res = cert([(balls, halves)], ['D 0 0 1.0 %r 400000' % float(RU)])
        if res and res[0][0] == '1': infeas += 1; leaves += 1; fout.write(json.dumps({'leaf': 'diam<1', 'iv': [[v.tolist(), lo, hi] for v, lo, hi in ivals]}) + '\n'); continue
    (f, z, kk), Ss, I, J = bestfan(S)
    if f < 1 - MARGIN:
        ch, E, c = cone_halves(z)
        bodies = [(balls, halves + ch[j]) for j in range(5)]
        res = []; tc = time.time()
        for j in range(5):
            rj = cert([bodies[j]], ['D 0 0 1.0 %r %d' % (float(RU), MAXB)])
            if not rj or rj[0][0] != '1':
                if NDUMP[0] < 6:
                    NDUMP[0] += 1; open((_paths_os.environ.get('RIEMANN_PATH_6F82B4B6BC', 'input-6f82b4b6bc-%d')) % NDUMP[0], 'w').write('1\n' + body_text(*bodies[j]) + '1\nD 0 0 1.0 %r %d\n' % (float(RU), MAXB))
                print(json.dumps({'fanfail': j, 'res': rj, 'sampled': round(f, 4), 'sec': round(time.time() - tc, 1)}), flush=True)
                break
            res.append(rj[0])
        if len(res) == 5:
            leaves += 1; fout.write(json.dumps({'leaf': 'fan', 'E': E.tolist(), 'c': c.tolist(), 'bounds': [float(x[1]) for x in res], 'iv': [[v.tolist(), lo, hi] for v, lo, hi in ivals]}) + '\n'); fout.flush(); continue
    # split along the critical pair of the best fan
    if kk < 0: kk = 0
    p, q = Ss[I[kk]].astype(float), Ss[J[kk]].astype(float); v = rat_unit(p - q)
    up = cert([(balls, halves)], ['S 0 %r %r %r %r' % tuple(float(x) for x in v), 'S 0 %r %r %r %r' % tuple(float(-x) for x in v)])
    hN, hNm = float(up[0][0]), float(up[1][0])
    lo, hi = dydn(max(1 - hNm, 1 - RU)), dyup(min(hN, RU))
    for (w, a_, b_) in ivals:
        if np.allclose(w, v): lo, hi = max(lo, a_), min(hi, b_)
    if hi <= lo:
        infeas += 1; leaves += 1; fout.write(json.dumps({'leaf': 'empty_interval', 'iv': [[w.tolist(), a, b] for w, a, b in ivals], 'v': v.tolist()}) + '\n'); continue
    mid = dy((lo + hi) / 2, 30)
    stack.append((ivals + [(v, mid, hi)], depth + 1, wbn, len(ivals))); stack.append((ivals + [(v, lo, mid)], depth + 1, wbn, len(ivals)))
    if nodes % 10 == 0: print(json.dumps({'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'unknown': unknown, 'open': len(stack), 'depth': depth, 'last': round(f, 4), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'done': not stack and unknown == 0, 'nodes': nodes, 'leaves': leaves, 'infeasible': infeas, 'unknown': unknown, 'open': len(stack), 'sec': round(time.time() - t0)}), flush=True)
