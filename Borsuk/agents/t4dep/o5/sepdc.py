#!/usr/bin/env python3
"""sepdc.py (agent t4dep): low5's dcegar5.py (copy of cex4/dcegar.py) with an ANCHORED mode for rule SEP-1c: the five contacts are fixed
to their cluster colours (clusters = components of contact distance < 1/2), so a 5-colouring of the far graph of Y is exactly an SEP-1c
colouring (the lists are the far-graph constraints to the anchored contacts), and a kill point z must, for every colour k, be far from
some point of class k (anchored contacts included).  Env SD_ANCHOR=1 (default) SEP-1c, 0 = unrestricted colouring (low5's original).
CONF: a blockers name (e.g. low5/crux5_r333) or a JSON {r, P}.  Usage: sepdc.py CONF t MAXPTS SEED OUTPREFIX [NPOOL]
Original header (low5):
cex4: diameter-constrained CEGAR at the crux (finite near-counterexample search).
Y = contacts (r = 1/3 unit triangle, crux convention: angles 90/210/330 in the x1x2-plane) + seed; ALL of Y has diam <= 1 and
lies in B(0, sqrt(1/3)).  Loop: 5-colour the far graph of Y at t (pairs >= t) by incremental CaDiCaL; UNSAT => a finite set of
diameter <= 1 at the crux whose far graph at t is not 5-colourable (every completion K has beta_5(K) >= t; t -> 1 would be a
counterexample).  SAT => kill point z: admissible (|z - y| <= 1 for all y, |z| <= R) with min_k max_{y in class k} |z - y| >= t
(pool of admissible candidates + SLSQP refinement; greedy extension fallback); add z.  STALL if none.
Usage: dcegar.py SEED.npy|none t MAXPTS SEED OUTPREFIX [NPOOL] [BODY.json]   (BODY: other contact set {r, P}; seed 'none')"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
import os
CONF, t = sys.argv[1], float(sys.argv[2]); MAXPTS, seed, outp = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NPOOL = int(sys.argv[6]) if len(sys.argv) > 6 else 40000
rng = np.random.default_rng(seed); ANCHOR = os.environ.get('SD_ANCHOR', '1') == '1'
if CONF.endswith('.json'):
    J = json.load(open(CONF)); RR = float(J['r']); P = np.array(J['P'], float)
else:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import blockers
    B = next(b for b in blockers.load_all() if b['name'] == CONF); RR = B['rf']; P = B['Xf'][:5]
R = np.sqrt(RR); KC = len(P); spec = 'none'
DP = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); cl = list(range(KC))
for _ in range(KC):
    for a in range(KC):
        for b in range(KC):
            if DP[a, b] < 0.5: cl[a] = cl[b] = min(cl[a], cl[b])
CLU = sorted(set(cl)); ACOL = [CLU.index(cl[a]) for a in range(KC)]
assert all(DP[a, b] < t for a in range(KC) for b in range(KC) if cl[a] == cl[b]), 'a cluster contains a far pair'
Y0 = P
assert np.allclose(Y0[:KC], P, atol=1e-9)
def pool(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    return np.vstack([d * (R * rng.uniform(0, 1, n) ** 0.25)[:, None], d * R * (1 - 1e-12)])
C = pool(NPOOL)
mx = np.sqrt(((C[:, None, :] - Y0[None]) ** 2).sum(-1)).max(1); C = C[mx <= 1.0]
Y0 = list(Y0)
while len(Y0) < 40 and len(C):                                   # random admissible seeds (keeps diam <= 1)
    z = C[rng.integers(len(C))]; Y0.append(z); C = C[np.sqrt(((C - z) ** 2).sum(1)) <= 1.0]
Y0 = np.array(Y0); C = pool(NPOOL); C = C[np.sqrt(((C[:, None, :] - Y0[None]) ** 2).sum(-1)).max(1) <= 1.0]
S = np.zeros((MAXPTS + 1, 4)); N = len(Y0); S[:N] = Y0
DC = np.zeros((len(C), MAXPTS + 1), np.float32); DC[:, :N] = np.sqrt(((C[:, None, :] - Y0[None]) ** 2).sum(-1))
sol = Cadical153(); V = lambda i, c: 5 * i + c + 1; sym = [ANCHOR]; nE = 0
if ANCHOR:
    for a in range(KC): sol.add_clause([V(a, ACOL[a])])
def add_vertex(i):
    global nE
    sol.add_clause([V(i, c) for c in range(5)])
    if i == 0: return
    dd = np.sqrt(((S[:i] - S[i]) ** 2).sum(1)); far = dd >= t
    if i < KC: far |= np.abs(dd - 1) <= 1e-9
    nb = np.flatnonzero(far)
    for j in nb.tolist():
        for c in range(5): sol.add_clause([-V(i, c), -V(j, c)])
    if len(nb) and not sym[0]: sol.add_clause([V(int(nb[0]), 0)]); sol.add_clause([V(i, 1)]); sym[0] = True
    nE += len(nb)
for i in range(N): add_vertex(i)
def model(n):
    if not sol.solve(): return None
    mm = set(l for l in sol.get_model() if l > 0); col = np.array([next(c for c in range(5) if V(i, c) in mm) for i in range(n)])
    for c in range(5):
        if not (col == c).any():                           # an unused (free) colour: move one non-contact vertex there (stays proper)
            k = np.bincount(col[KC:], minlength=5).argmax(); col[KC + np.flatnonzero(col[KC:] == k)[0]] = c
    return col
def gval(z, n, col):
    dd = np.sqrt(((S[:n] - z) ** 2).sum(1)); return min(dd[col == k].max() for k in range(5)), dd.max()
def kill(n, col):
    global C, DC
    if len(C) == 0: return -1, None
    G = np.full(len(C), np.inf, np.float32)
    for k in range(5): G = np.minimum(G, DC[:, :n][:, col == k].max(1))
    order = np.argsort(-G)[:10]; best = (float(G[order[0]]), C[order[0]].copy())
    for o in order:
        z = C[o].copy()
        dd = np.sqrt(((S[:n] - z) ** 2).sum(1)); wit = [np.flatnonzero(col == k)[np.argmax(dd[col == k])] for k in range(5)]
        act = np.flatnonzero(dd > 0.8)
        cons = [{'type': 'ineq', 'fun': lambda w, wit=wit: ((w[:4] - S[wit]) ** 2).sum(1) - w[4] ** 2},
                {'type': 'ineq', 'fun': lambda w, act=act: 1 - ((w[:4] - S[act]) ** 2).sum(1)},
                {'type': 'ineq', 'fun': lambda w: RR - w[:4] @ w[:4]}]
        res = minimize(lambda w: -w[4], np.r_[z, G[o]], constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-13})
        w = res.x[:4] * (1 - 1e-12)
        g, dmax = gval(w, n, col)
        if dmax <= 1.0 and w @ w <= RR and g > best[0]: best = (g, w)
    return best
def greedy(n, col):
    M = np.stack([DC[:, :n][:, col == k].max(1) for k in range(5)], 1)
    for o in np.argsort(-M.min(1)).tolist():
        ok = np.flatnonzero(M[o] < t)
        if len(ok) == 0: return C[o].copy()
        k = ok[np.argmin(M[o, ok])]; M[:, k] = np.maximum(M[:, k], np.sqrt(((C - C[o]) ** 2).sum(1)))
    return None
t0 = time.time(); res = 'MAXPTS'; col = None
while N < MAXPTS:
    col = model(N)
    if col is None: res = 'UNSAT'; break
    g, z = kill(N, col)
    if g < t:
        z = greedy(N, col)
        if z is None: res = 'STALL'; print(json.dumps({'event': 'stall', 'N': N, 'best_g': round(g, 5), 'pool': len(C)}), flush=True); break
    S[N] = z; add_vertex(N)
    dz = np.sqrt(((C - z) ** 2).sum(1)); keep = dz <= 1.0; DC[:, N] = dz; C = C[keep]; DC = DC[keep]
    N += 1
    if len(C) < 2000:                                            # refill the admissible pool near existing candidates/points
        base = np.vstack([C, S[:N]]); newc = base[rng.integers(len(base), size=20000)] + rng.normal(scale=0.03, size=(20000, 4))
        newc = newc[(newc * newc).sum(1) <= RR]
        dn = np.sqrt(((newc[:, None, :] - S[None, :N]) ** 2).sum(-1)); ok = dn.max(1) <= 1.0
        C = np.vstack([C, newc[ok]]); D2 = np.zeros((len(newc[ok]), MAXPTS + 1), np.float32); D2[:, :N] = dn[ok]; DC = np.vstack([DC, D2])
    if N % 50 == 0: print(json.dumps({'N': N, 'farE': nE, 'g': round(float(g), 4), 'pool': len(C), 'sec': round(time.time() - t0, 1)}), flush=True)
Yf = S[:N]; D = np.sqrt(((Yf[:, None] - Yf[None]) ** 2).sum(-1))
print(json.dumps({'conf': CONF, 'anchor': ANCHOR, 'clusters': [[a for a in range(KC) if cl[a] == c] for c in CLU], 't': t, 'result': res, 'N': N, 'farE': nE,
                  'maxdist': float(D.max()), 'sec': round(time.time() - t0, 1)}), flush=True)
np.save(outp + '_Y.npy', Yf)
if col is not None: np.save(outp + '_col.npy', col)
