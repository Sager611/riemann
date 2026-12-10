"""rlib: rigorous node bodies for constant-width support trees (P16/P17).  All constraint data are exact doubles; every derived
constraint is a valid outer bound (Fractions + outward rounding); bounds come from Borsuk/code/cert4.c (interval arithmetic).
See Borsuk/notes/p17_tree_soundness.md (T1-T4)."""
import os as _paths_os
import numpy as np, json, subprocess, os, math
from fractions import Fraction as Fr
CERT = os.environ.get('RT_CERT', (_paths_os.environ.get('RIEMANN_PATH_F3E49FEF76', 'input-f3e49fef76')))
def fup(F):     # smallest double >= F
    x = float(F)
    return x if Fr(x) >= F else math.nextafter(x, math.inf)
def fdn(F):
    x = float(F)
    return x if Fr(x) <= F else math.nextafter(x, -math.inf)
def dyad(x, bits):
    return float(Fr(round(float(x) * 2 ** bits), 2 ** bits))
def dyvec(v, bits=30):
    v = np.asarray(v, float); v = v / np.linalg.norm(v); return np.array([dyad(x, bits) for x in v])
def norm_bounds(w):
    n2 = sum(Fr(float(x)) ** 2 for x in w); s = math.sqrt(float(n2)); lo, hi = s, s
    while Fr(lo) ** 2 > n2: lo = math.nextafter(lo, -math.inf)
    while Fr(hi) ** 2 < n2: hi = math.nextafter(hi, math.inf)
    return lo, hi
def sqrt_up(F):
    s = math.sqrt(float(F))
    while Fr(s) ** 2 < F: s = math.nextafter(s, math.inf)
    return s
def rad2_up(r):   # (r)^2 rounded up, r a Fraction or float upper bound of a radius
    return fup(Fr(r) ** 2)
class Iv:
    """support interval h_K(w) in [lo, hi] for an exact (dyadic, nearly unit) direction w"""
    def __init__(self, w, lo, hi):
        self.w = np.array(w, float); self.lo = float(lo); self.hi = float(hi); self.nwl, self.nwu = norm_bounds(self.w)
        self.eps = max(self.nwu - 1.0, 1.0 - self.nwl, 0.0) + 1e-15     # >= | w/|w| - w |
    def slabs(self):   # K ⊂ {lo - |w| <= <x,w> <= hi}
        return [(self.w, self.hi), (-self.w, fup(-(Fr(self.lo) - Fr(self.nwu))))]
    def key(self): return json.dumps([self.w.tolist(), self.lo, self.hi])
def shift_body(balls, halves, w, eps):
    """outer bound of (N + w/|w|) for N = balls ∩ halves: balls (c + w, r + eps + delta), halves a.x <= b + a.w + |a| eps"""
    out_b, out_h = [], []
    for c, r2 in balls:
        cw = [Fr(float(a)) + Fr(float(b)) for a, b in zip(c, w)]; cf = [float(x) for x in cw]
        delta = sum((x - Fr(y)) ** 2 for x, y in zip(cw, cf)); r = Fr(sqrt_up(Fr(float(r2)))) + Fr(eps) + Fr(sqrt_up(delta)) if delta else Fr(sqrt_up(Fr(float(r2)))) + Fr(eps)
        out_b.append((np.array(cf), rad2_up(r)))
    for a, b in halves:
        aw = sum(Fr(float(x)) * Fr(float(y)) for x, y in zip(a, w)); na = Fr(sqrt_up(sum(Fr(float(x)) ** 2 for x in a)))
        out_h.append((np.array(a, float), fup(Fr(float(b)) + aw + na * Fr(eps))))
    return out_b, out_h
def body_text(balls, halves):
    s = '%d %d\n' % (len(balls), len(halves))
    for c, r2 in balls: s += ' '.join(repr(float(x)) for x in c) + ' ' + repr(float(r2)) + '\n'
    for a, b in halves: s += ' '.join(repr(float(x)) for x in a) + ' ' + repr(float(b)) + '\n'
    return s
def cert(bodies, queries, timeout=7200):
    txt = '%d\n' % len(bodies) + ''.join(body_text(*b) for b in bodies) + '%d\n' % len(queries) + ''.join(q + '\n' for q in queries)
    r = subprocess.run([CERT], input=txt, capture_output=True, text=True, timeout=timeout)
    return [l.split() for l in r.stdout.strip().splitlines()]
def load_root(path):
    R = json.load(open(path))
    root = {'balls': [(np.array(c, float), float(r2)) for c, r2 in R['balls']], 'halves': [(np.array(a, float), float(b)) for a, b in R['halves']],
            'R': float(R['R']), 'init': [Iv(v, lo, hi) for v, lo, hi in R.get('init', [])]}
    return root
def witness(root, N_balls, N_halves, iv, tol=0.003, maxb=60000):
    """certified enclosing ball (c, r) of T = N ∩ {<x,w> >= lo - 1e-7} ∩ (Ω + w/|w|), or 'empty', or None"""
    sb, sh = shift_body(N_balls, [h for h in N_halves if not (np.array_equal(h[0], iv.w) or np.array_equal(h[0], -iv.w))], iv.w, iv.eps)
    Tb = N_balls + sb; Th = N_halves + sh + [(-iv.w, fup(-(Fr(iv.lo) - Fr(1e-7))))]
    res = cert([(Tb, Th)], ['E 0', 'C 0'])
    if not res: return None
    if res[0][0] == '1': return 'empty'
    if res[1][0] == 'nan': return None
    c = np.array([dyad(float(x), 40) for x in res[1]])
    res = cert([(Tb, Th), ([(c, 0.0)], [])], ['M 0 1 %r %r %d' % (tol, 2 * root['R'] + 2, maxb)])
    if not res or res[0][0] != '1': return None
    return c, max(float(res[0][1]), 0.0)
def witness_balls(iv, c, r):
    """K ⊂ B(c, 1 + r) ∩ B(c - w/|w|, 1 + r + eps')"""
    b1 = (c, rad2_up(Fr(1) + Fr(r)))
    cw = [Fr(float(a)) - Fr(float(b)) for a, b in zip(c, iv.w)]; cf = np.array([float(x) for x in cw])
    delta = sum((x - Fr(y)) ** 2 for x, y in zip(cw, cf)); extra = Fr(sqrt_up(delta)) if delta else Fr(0)
    b2 = (cf, rad2_up(Fr(1) + Fr(r) + Fr(iv.eps) + extra))
    return [b1, b2]
def node_halves(root, ivals):
    h = list(root['halves'])
    for iv in ivals: h += iv.slabs()
    return h
def support_bounds(balls, halves, w):
    res = cert([(balls, halves)], ['S 0 %r %r %r %r' % tuple(float(x) for x in w), 'S 0 %r %r %r %r' % tuple(-float(x) for x in w)])
    return float(res[0][0]), float(res[1][0])
def fan_pieces(z, bits=20):
    """exact cone halfspaces of the fan z (rotation params + apex): C_j = {x : (E_k - E_j).x <= (E_k - E_j).c}, b rounded up"""
    import sys; sys.path.insert(0, 'Borsuk/code')
    from p6_cones import rot, SIMP
    E = SIMP @ rot(np.asarray(z[:6], float)).T; E = np.array([[dyad(x, bits) for x in e] for e in E]); c = np.array([dyad(x, bits) for x in z[6:]])
    pieces = []
    for j in range(5):
        hs = []
        for k in range(5):
            if k == j: continue
            a = E[k] - E[j]; assert all(Fr(float(a[d])) == Fr(float(E[k][d])) - Fr(float(E[j][d])) for d in range(4))
            hs.append((a, fup(sum(Fr(float(a[d])) * Fr(float(c[d])) for d in range(4)))))
        pieces.append(hs)
    return pieces, E, c
def certify_fan(root, balls, halves, z, maxb=200000):
    pieces, E, c = fan_pieces(z); out = []
    for j in range(5):
        res = cert([(balls, halves + pieces[j])], ['D 0 0 1.0 %r %d' % (root['R'], maxb)])
        if not res or res[0][0] != '1': return None, j
        out.append(float(res[0][1]))
    return {'E': E.tolist(), 'c': c.tolist(), 'bounds': out}, -1
def diam_lt1(root, balls, halves, maxb=200000):
    res = cert([(balls, halves)], ['D 0 0 1.0 %r %d' % (root['R'], maxb)])
    return bool(res) and res[0][0] == '1'
def is_empty(balls, halves):
    res = cert([(balls, halves)], ['E 0'])
    return bool(res) and res[0][0] == '1'

# ---------------- heuristics (sampling, fans): no rigour needed ----------------
def inside(X, balls, halves):
    o = np.ones(len(X), bool)
    for c, r2 in balls: o &= ((X - c) ** 2).sum(1) <= r2
    for a, b in halves: o &= X @ a <= b
    return o
def sample(balls, halves, N, R, rng):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s_ = np.full(N, R)
    for c, r2 in balls:
        dc = d @ c; s_ = np.minimum(s_, dc + np.sqrt(np.maximum(dc * dc - c @ c + r2, 0)))
    for a, b in halves:
        da = d @ a; p_ = da > 1e-12; s_[p_] = np.minimum(s_[p_], b / da[p_])
    B = d * s_[:, None] * (1 - 1e-9); B = B[inside(B, balls, halves)]
    X = rng.uniform(-1, 1, (8 * N, 4)) * R; X = X[inside(X, balls, halves)][:N // 4]
    return np.concatenate([B, X]).astype(np.float32)
_lib = {}
LASTDD = [None]
def bestfan(S, rng, margin, fanlib, lo=0.95):
    import ctypes, sys
    sys.path.insert(0, 'Borsuk/code')
    from p6_survey import d2
    from p6_cones import rot, SIMP
    if 'c' not in _lib:
        _lib['c'] = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); _lib['c'].worst.restype = ctypes.c_long
    lib_c = _lib['c']; P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    S = np.ascontiguousarray(S); n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(dd[a[m], b[m]]).astype(np.float32)); del dd, a, b, m
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD, kind='stable'); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]; LASTDD[0] = DD
    if len(I) == 0 or DD[0] < 1 - margin: return (float(DD[0]) if len(I) else 0.0, None, -1), S, I, J
    alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        kk = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return (float(DD[kk]), int(kk)) if kk >= 0 else (lo, -1)
    best = (9, None, -1)
    for z in fanlib:
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - margin: return best, S, I, J
    starts = sorted(fanlib, key=lambda z: phi(z)[0])[:2] + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]]
    for z0 in starts:
        z = np.array(z0, float).copy(); f, kk = phi(z); sig = np.r_[np.full(6, 0.15), np.full(4, 0.02)]
        for it in range(200):
            Z = z[None] + sig[None] * rng.normal(size=(6, 10)); fs = [phi(q)[0] for q in Z]; o_ = int(np.argmin(fs))
            if fs[o_] < f: z, f = Z[o_], fs[o_]
            else: sig *= 0.9
            if sig[0] < 2e-3 or f < 1 - margin: break
        f, kk = phi(z)
        if f < best[0]: best = (f, z, kk)
        if f < 1 - margin: fanlib.append(z); break
    return best, S, I, J

# ---------------- accurate fan evaluation (cert4 'F': piece diameters by alternating support points) ----------------
def fan_dyadic(z, bits=20):
    import sys; sys.path.insert(0, 'Borsuk/code')
    from p6_cones import rot, SIMP
    E = SIMP @ rot(np.asarray(z[:6], float)).T; E = np.array([[dyad(x, bits) for x in e] for e in E]); c = np.array([dyad(x, bits) for x in z[6:]])
    return E, c
def fan_eval(balls, halves, zs):
    """max piece diameter (lower-bound quality, local search) for each fan z in zs"""
    lines = []
    for z in zs:
        E, c = fan_dyadic(z); lines.append(' '.join(repr(float(x)) for x in E.ravel()) + ' ' + ' '.join(repr(float(x)) for x in c))
    txt = '1\n' + body_text(balls, halves) + '1\nF 0 %d\n' % len(zs) + '\n'.join(lines) + '\n'
    r = subprocess.run([CERT], input=txt, capture_output=True, text=True, timeout=7200)
    out = []
    for l in r.stdout.strip().splitlines():
        parts = [p.split() for p in l.split('|')]; out.append([float(p[0]) for p in parts])
    return out
def optfan_exact(balls, halves, z0s, rng, iters=40, pop=8, target=None):
    best = None
    vals = fan_eval(balls, halves, z0s)
    for z, v in zip(z0s, vals):
        if best is None or max(v) < best[0]: best = (max(v), np.array(z, float))
    z, f = best[1].copy(), best[0]; sig = np.r_[np.full(6, 0.08), np.full(4, 0.015)]
    for it in range(iters):
        Z = [z + sig * rng.normal(size=10) for _ in range(pop)]; V = [max(v) for v in fan_eval(balls, halves, Z)]; o = int(np.argmin(V))
        if V[o] < f: z, f = Z[o], V[o]; sig *= 1.1
        else: sig *= 0.8
        if target is not None and f < target: break
        if sig[0] < 1e-3: break
    return f, z
