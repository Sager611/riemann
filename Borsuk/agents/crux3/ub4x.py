#!/usr/bin/env python3
"""ub4x.py (agent crux3): EXACT adversary for UB(1) in the Open4 row (exact unit pairs).  Points are exact rationals: start with the
exact contacts (cert4u's constructions: crux4 | neardeg | body:<json>:<p/q>); each new point is z = x + u with x already in the set and
u an exact rational unit vector (inverse stereographic projection of a rational point), chosen so that z lands in x's cell of a
currently good sampled rotation (then (x, z) is an EXACT diametral pair in one closed cell) and blocks the most good rotations;
admissibility is checked in exact arithmetic (z strictly inside B(0, R), within 1 of every point incl. contacts).  E_1 = mean number of
cells containing an exact unit pair (pairs recorded by construction + all other exact unit pairs).
Usage: ub4x.py CONF NROT STEPS SEED OUT.json"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, math, numpy as np
from fractions import Fraction as Fr
CONF, NROT, STEPS, seed, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
saved = list(sys.argv); sys.argv = ['cert4u.py', '/dev/null', CONF, '1', '1', (_paths_os.path.join(_paths_tmp(), 'crux3_ub4x'))]
src = open('Borsuk/agents/crux3/cert4u.py').read().split("Qf = np.array")[0].replace("Y = np.load(sys.argv[1])[:, :4];", "Y = None;")
g = {}; exec(compile(src, 'cert4u_head', 'exec'), g); sys.argv = saved
Q, R2 = g['Q'], g['R2']; rng = np.random.default_rng(seed)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)                                   # (NROT, 5, 4)
import os as _os
if _os.environ.get('FAMILY'):          # a FINITE FAMILY of fans (direction sets, shape (N, 5, 4)) instead of a Haar sample:
    DIRS = np.load(_os.environ['FAMILY']).astype(float); NROT = len(DIRS)   # the adversary then tries to block every member
def cell(y): return np.argmax(np.einsum('d,nkd->nk', y, DIRS), 1)        # (NROT,)
def rat_unit(v, D=10 ** 6):                                             # exact rational unit vector near v (stereographic from -e4/+e4)
    v = np.asarray(v, float) / np.linalg.norm(v); sg = 1.0 if v[3] < 0.5 else -1.0; w = v.copy(); w[3] *= sg
    t = [Fr(int(round(w[k] / (1 - w[3]) * D)), D) for k in range(3)]; n2 = sum(c * c for c in t)
    u = [2 * c / (n2 + 1) for c in t] + [(n2 - 1) / (n2 + 1)]; u[3] *= int(sg); assert sum(c * c for c in u) == 1; return u
pts = [list(q) for q in Q]; F = np.array([[float(c) for c in p] for p in pts]); C = np.array([cell(f) for f in F])  # (n, NROT)
units = []                                                             # exact unit pairs (i, j)
for i in range(4):
    for j in range(i + 1, 4):
        if sum((a - b) ** 2 for a, b in zip(pts[i], pts[j])) == 1: units.append((i, j))
def badcells():
    bad = np.zeros((NROT, 5), bool)
    for i, j in units:
        same = C[i] == C[j]; bad[np.arange(NROT)[same], C[i][same]] = True
    return bad
BC = badcells(); log = []
Rf = math.sqrt(float(R2)); Pf = np.array([[float(c) for c in q] for q in Q])
dd = rng.normal(size=(120000, 4)); dd /= np.linalg.norm(dd, axis=1, keepdims=True)
POOL = dd * (Rf * rng.uniform(0.80, 1.0, len(dd)) ** 0.5)[:, None]
ok = (POOL * POOL).sum(1) < Rf * Rf
for q in Pf: ok &= ((POOL - q) ** 2).sum(1) <= 1
POOL = POOL[ok]; alive = np.ones(len(POOL), bool)
for f in F: alive &= ((POOL - f) ** 2).sum(1) <= 1
def grow(STEPS):
  global pts, F, C, units, BC, alive
  globals()['stall_n'] = 0
  for step in range(STEPS):
      good = ~BC.any(1); G = np.flatnonzero(good)
      if len(G) == 0: break
      best = None
      for trial in range(int(__import__('os').environ.get('TRIALS', '20'))):
          i = rng.integers(len(pts)); x = F[i]; nx = np.linalg.norm(x)
          if nx < 1e-9: continue
          c = (float(R2) - nx * nx - 1) / (2 * nx)                  # z = x + u inside the ball  <=>  <x^, u> < c
          if c <= -1: continue
          xh = x / nx; W = rng.normal(size=(300, 4)); W -= np.outer(W @ xh, xh); W /= np.linalg.norm(W, axis=1, keepdims=True)
          amax = math.acos(max(-1.0, min(1.0, -c))); al = amax * np.sqrt(rng.uniform(0, 1, 300)) * 0.999
          U = -np.outer(np.cos(al), xh) + W * np.sin(al)[:, None]; Z = x + U
          ok = (Z * Z).sum(1) < float(R2) - 1e-7
          D2 = ((Z[:, None, :] - F[None]) ** 2).sum(-1); D2[:, i] = 0; ok &= D2.max(1) <= 1 - 1e-7
          if not ok.any(): continue
          Zk = Z[ok]; Uk = U[ok]; CZ = np.argmax(np.einsum('cd,nkd->cnk', Zk, DIRS), 2)       # (c, NROT)
          blocks = ((CZ == C[i][None]) & good[None]).sum(1)
          j = int(np.argmax(blocks))
          if blocks[j] > 0 and (best is None or blocks[j] > best[0]): best = (int(blocks[j]), i, Uk[j])
      if best is None:
          stall_n = globals().get('stall_n', 0) + 1; globals()['stall_n'] = stall_n
          if stall_n >= int(__import__('os').environ.get('MAXSTALL', '1')): print(json.dumps({'event': 'stall', 'n': len(pts)}), flush=True); break
          continue
      globals()['stall_n'] = 0
      _, i, u = best; ue = rat_unit(u); z = [pts[i][k] + ue[k] for k in range(4)]
      ok = sum(c * c for c in z) < R2 and all(sum((a - b) ** 2 for a, b in zip(z, p)) <= 1 for p in pts)
      if not ok: continue
      pts.append(z); zf = np.array([float(c) for c in z]); F = np.vstack([F, zf]); C = np.vstack([C, cell(zf)]); alive &= ((POOL - zf) ** 2).sum(1) <= 1
      for j in range(len(pts) - 1):
          if sum((a - b) ** 2 for a, b in zip(z, pts[j])) == 1: units.append((j, len(pts) - 1))
      BC = badcells()
      if step % 10 == 0: print(json.dumps({'step': step, 'n': len(pts), 'unit_pairs': len(units), 'E1': float(BC.sum(1).mean()), 'P_good': float((~BC.any(1)).mean())}), flush=True)
import os
if os.environ.get('START'):            # warm start from an exact adversary of the same configuration (contacts must match exactly)
    JS = json.load(open(os.environ['START'])); P0 = [[Fr(c) for c in p] for p in JS['points']]
    assert [list(p) for p in P0[:4]] == [list(q) for q in pts[:4]], 'START contacts differ'
    pts = [list(p) for p in P0]; F = np.array([[float(c) for c in p] for p in pts]); C = np.array([cell(f) for f in F])
    units = [tuple(u) for u in JS['unit_pairs']]
    assert all(sum((a - b) ** 2 for a, b in zip(pts[i], pts[j])) == 1 for i, j in units)
    alive = np.ones(len(POOL), bool)
    for f in F: alive &= ((POOL - f) ** 2).sum(1) <= 1
    BC = badcells(); print(json.dumps({'start': os.environ['START'], 'n': len(pts), 'E1': float(BC.sum(1).mean())}), flush=True)
grow(STEPS)
best_E1, best_state = float(BC.sum(1).mean()), (list(pts), F.copy(), C.copy(), list(units))
for lns in range(int(os.environ.get('LNS', '0'))):
    contrib = []
    for i in range(int(os.environ.get('KEEPFIRST', '4')), len(pts)):
        keep = [j for j in range(len(pts)) if j != i]; idx = {j: k for k, j in enumerate(keep)}
        U2 = [(idx[a_], idx[b_]) for a_, b_ in units if a_ != i and b_ != i]
        bad = np.zeros((NROT, 5), bool); Ck = C[keep]
        for a_, b_ in U2:
            same = Ck[a_] == Ck[b_]; bad[np.arange(NROT)[same], Ck[a_][same]] = True
        contrib.append((bad.sum(1).mean(), i))
    contrib.sort(reverse=True); drop = set(i for _, i in contrib[:max(1, (len(pts) - 4) // 5)])
    keep = [j for j in range(len(pts)) if j not in drop]; idx = {j: k for k, j in enumerate(keep)}
    pts = [pts[j] for j in keep]; F = F[keep]; C = C[keep]; units = [(idx[a_], idx[b_]) for a_, b_ in units if a_ in idx and b_ in idx]
    alive = np.ones(len(POOL), bool)
    for f in F: alive &= ((POOL - f) ** 2).sum(1) <= 1
    BC = badcells(); grow(400); e = float(BC.sum(1).mean())
    print(json.dumps({'lns_round': lns, 'n': len(pts), 'E1': e, 'best_E1': max(e, best_E1)}), flush=True)
    if e > best_E1: best_E1, best_state = e, (list(pts), F.copy(), C.copy(), list(units))
pts, F, C, units = best_state; BC = badcells()
res = {'config': CONF, 'R2': str(R2), 'n_points': len(pts), 'unit_pairs': units, 'E1': float(BC.sum(1).mean()), 'P_good': float((~BC.any(1)).mean()),
       'haar': NROT, 'seed': seed, 'checks': 'exact: z = x + u with u an exact rational unit vector; every point strictly inside B(0,R) except the contacts; all distances <= 1',
       'contacts': [[str(c) for c in q] for q in Q], 'points': [[str(c) for c in p] for p in pts]}
json.dump(res, open(OUT, 'w')); print(json.dumps({k: res[k] for k in ('config', 'n_points', 'E1', 'P_good')} | {'n_unit_pairs': len(units)}), flush=True)
