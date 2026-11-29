#!/usr/bin/env python3
"""How many exact witness points does a fan need?  Y = crux triangle (+ frame pairs p±, q±) + greedy completion points
(boundary points of N(Y) = B(0,R) ∩ ⋂_{y∈Y} B(y,1) farthest from 0, which keep diam(Y) <= 1).  For |Y| along the way:
best fan on N(Y) with accurate piece diameters (cert4 F, ES), verified by cert4 M.  Usage: p19_witness.py SEED NMAX STEP"""
import sys, json, numpy as np, time
sys.path.insert(0, 'Borsuk/code')
import rlib
from fractions import Fraction as Fr
seed, NMAX, STEP = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
R = float(1 / np.sqrt(3)); R2 = rlib.fup(Fr(1, 3)) 
P = [np.array([R, 0, 0, 0]), np.array([-R / 2, 0.5, 0, 0]), np.array([-R / 2, -0.5, 0, 0])]
Y = [p.copy() for p in P]
# frame pairs: p± = z + (0,0,±1/2,x4), q- = w + (0,0,x3,-h), q+ = q- + e4 with random feasible z, w
def feasible(pt, Y): return np.linalg.norm(pt) <= R + 1e-12 and all(np.linalg.norm(pt - y) <= 1 + 1e-12 for y in Y)
for _ in range(2000):
    z = rng.uniform(-0.25, 0.25, 2); x4 = rng.uniform(-0.1, 0.1)
    pp, pm = np.r_[z, 0.5, x4], np.r_[z, -0.5, x4]
    if feasible(pp, Y) and feasible(pm, Y): Y += [pp, pm]; break
for _ in range(2000):
    w = rng.uniform(-0.25, 0.25, 3); h = rng.uniform(0.5, R)
    qm = np.r_[w, -h]; qp = qm + np.array([0, 0, 0, 1.0])
    if np.linalg.norm(qp - qm) <= 1 + 1e-12 and feasible(qm, Y) and feasible(qp, Y) and abs(qm[2]) <= 0.5: Y += [qm, qp]; break
print(json.dumps({'base': len(Y)}), flush=True)
INFL = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
def body(Y):
    balls = [(np.zeros(4), R2)] + [(np.array([rlib.dyad(x, 40) for x in y]), rlib.rad2_up(Fr(1) + Fr(1e-11) + (Fr(INFL) if i >= 7 else 0))) for i, y in enumerate(Y)]
    halves = [(np.array([0, 0, 1.0, 0]), 0.5), (np.array([0, 0, -1.0, 0]), 0.5), (np.array([0, 0, 0, 1.0]), 0.5)]
    return balls, halves
fl = []; zbest = None
while len(Y) <= NMAX:
    balls, halves = body(Y)
    if (len(Y) - 7) % STEP == 0 or len(Y) == NMAX:
        S = rlib.sample(balls, halves, 4000, R, rng)
        (f, z, kk), Ss, I, J = rlib.bestfan(S, rng, 0.015, fl, lo=0.9)
        starts = ([z] if z is not None else []) + ([zbest] if zbest is not None else []) + [np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)] for _ in range(6)]
        fb, zb = rlib.optfan_exact(balls, halves, starts, rng, iters=40); zbest = zb
        pieces, E, cc = rlib.fan_pieces(zb); mx = []
        for j in range(5):
            res = rlib.cert([(balls, halves + pieces[j])], ['M 0 0 0.003 %r 2000000' % R]); mx.append(float(res[0][1]) if res and res[0][0] == '1' else str(res))
        print(json.dumps({'n': len(Y), 'sampled': round(f, 4), 'F': round(fb, 4), 'M': [x if isinstance(x, str) else round(x, 4) for x in mx]}), flush=True)
    # greedy completion: farthest-from-0 point of N(Y) in a random direction (support point), via barrier S query
    best = None
    for t in range(12):
        u = rng.normal(size=4); u /= np.linalg.norm(u)
        txt = rlib.cert([(balls, halves)], ['C 0'])
        # support point: use sampling of the boundary in direction u
        Sb = rlib.sample(balls, halves, 600, R, rng).astype(float)
        if len(Sb) == 0: continue
        k = int(np.argmax(Sb @ u)); cand = Sb[k] * (1 - 1e-9)
        if feasible(cand, Y):
            sc = np.linalg.norm(cand)
            if best is None or sc > best[0]: best = (sc, cand)
    if best is None: break
    Y.append(best[1])
