#!/usr/bin/env python3
"""D15: icosian quasicrystal pools.  Q = {x in I : |x| <= R, |x*| <= Rs}, I = icosian ring (Z-span of the 120 unit
icosians = H4 roots of d1.icosians()), x* = Galois conjugate (sqrt5 -> -sqrt5).  Q is H4-invariant and exact over Q(sqrt5).
For each squared distance s (exact (p + q*phi)/16) with enough pairs: whole-pool 5-colouring of the s-graph (tabu);
COLOURED kills every subset of Q of diameter sqrt(s).  Usage: icosian_pool.py R Rs MINDEG OUT"""
import os as _paths_os
import sys, json, itertools, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
from tabu import colour_tabu
R, Rs, MINDEG, out = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
d1.set_field('Q5'); roots = d1.icosians()
# exact coordinates as pairs (a, b) meaning a + b*sqrt5, scaled by 4 to clear denominators
def num(u): return (int(4 * u.a), int(4 * u.b))
assert all(4 * u.a == int(4 * u.a) and 4 * u.b == int(4 * u.b) for r in roots for u in r)
RA = np.array([[num(u)[0] for u in r] for r in roots], np.int64); RB = np.array([[num(u)[1] for u in r] for r in roots], np.int64)
PHI = (1 + np.sqrt(5.0)) / 2; PHIC = (1 - np.sqrt(5.0)) / 2   # d1's Q5 generator w = phi (w^2 = w + 1)
def fl(A, B): return (A + B * PHI) / 4.0
def cj(A, B): return (A + B * PHIC) / 4.0
pts = {(0,) * 8}; frontier = [(np.zeros(4, np.int64), np.zeros(4, np.int64))]
while frontier:
    nf = []
    for A, B in frontier:
        for k in range(120):
            A2, B2 = A + RA[k], B + RB[k]
            key = tuple(A2.tolist() + B2.tolist())
            if key in pts: continue
            x = fl(A2, B2); xs = cj(A2, B2)
            if x @ x <= R * R + 1e-9 and xs @ xs <= Rs * Rs + 1e-9:
                pts.add(key); nf.append((A2, B2))
    frontier = nf
P = np.array(sorted(pts), np.int64); A_, B_ = P[:, :4], P[:, 4:]; X = fl(A_, B_); n = len(X)
print(json.dumps({'R': R, 'Rs': Rs, 'points': n}), flush=True)
import os as _o   # DONE_SKIP: window already in OUT
if MINDEG < 1000 and _o.path.exists(out) and any(json.loads(l).get('R') == R and json.loads(l).get('Rs') == Rs and json.loads(l).get('window_done') for l in open(out) if l.startswith('{')): print('window done'); sys.exit()
if MINDEG >= 1000: sys.exit()
import hashlib, os
sig = hashlib.sha1(np.ascontiguousarray(P).tobytes()).hexdigest()[:16]; seenf = (_paths_os.environ.get('RIEMANN_PATH_096A99371C', 'input-096a99371c.txt'))
known = dict(l.split() for l in open(seenf)) if os.path.exists(seenf) else {}
if sig in known: print(json.dumps({'R': R, 'Rs': Rs, 'duplicate_of': known[sig]})); sys.exit()
with open(seenf, 'a') as f: f.write('%s %s,%s' % (sig, R, Rs) + chr(10))
# squared distances exactly: (a + b phi)^2 = a^2 + b^2 + (2ab + b^2) phi -> integer pair (p, q), value (p + q phi)/16
def d2pair(i, J):
    dA = A_[J] - A_[i]; dB = B_[J] - B_[i]
    return (dA * dA + dB * dB).sum(1), (2 * dA * dB + dB * dB).sum(1)
iu, ju = np.triu_indices(n, 1)
PP = np.empty(len(iu), np.int64); QQ = np.empty(len(iu), np.int64)
for c0 in range(0, len(iu), 2000000):
    I_, J_ = iu[c0:c0 + 2000000], ju[c0:c0 + 2000000]; dA = A_[J_] - A_[I_]; dB = B_[J_] - B_[I_]
    PP[c0:c0 + len(I_)] = (dA * dA + dB * dB).sum(1); QQ[c0:c0 + len(I_)] = (2 * dA * dB + dB * dB).sum(1)
key = PP * 100000 + QQ; order = np.argsort(key, kind='stable'); ks = key[order]
bounds = np.flatnonzero(np.diff(ks)) + 1; groups = np.split(order, bounds)
for grp in sorted(groups, key=lambda g_: -(PP[g_[0]] + QQ[g_[0]] * PHI)):
    p, q = int(PP[grp[0]]), int(QQ[grp[0]])
    U = iu[grp].astype(np.int32); V = ju[grp].astype(np.int32)
    deg = np.bincount(np.concatenate([U, V]), minlength=n)
    if deg.max() < MINDEG: continue
    best = None
    for sd in (1, 2, 3):
        c, conf = colour_tabu(n, U, V, 5, iters=500000 * sd, seed=sd); best = conf if best is None else min(best, conf)
        if conf == 0: assert not np.any(c[U] == c[V]); break
    r = {'R': R, 'Rs': Rs, 'n': n, 's': [p, q], 'sval': (p + q * PHI) / 16, 'edges': int(len(U)), 'maxdeg': int(deg.max()), 'whole_conf': int(best)}
    with open(out, 'a') as f: f.write(json.dumps(r) + '\n')
print('done')
with open(out, 'a') as f: f.write(json.dumps({'R': R, 'Rs': Rs, 'window_done': True}) + chr(10))
