#!/usr/bin/env python3
"""famcegar.py (agent crux3): CEGAR for a SET-DEPENDENT FINITE-FAMILY rule on Open4: family F of central simplex fans (direction sets);
rule: colour X by the first member of F with no cell holding an exact unit pair of X (margin version: no pair ≥ T).  Adversary: ub4x.py
with FAMILY = F (greedy exact unit pairs; it tries to block every member); if it blocks all of F (P_good = 0 on F), the blocking set X
is answered by adding the best central fan for X (min over rotations of the max same-cell distance of X; random rotations + Nelder–Mead)
to F.  Starts from the two pole fans (ub38).  Numerical (the adversary is a heuristic).  The adversary keeps its set across rounds (START = previous set, KEEPFIRST = its size, no LNS), starting from an exact witness set
that blocks both pole fans (hybrid4b.py).  Usage: famcegar.py CONF ROUNDS SEED OUTPREFIX START.json [STEPS]"""
import sys, os, json, subprocess, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
CONF, ROUNDS, seed, OUTP, START = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]; STEPS = int(sys.argv[6]) if len(sys.argv) > 6 else 300
rng = np.random.default_rng(seed); PY = sys.executable
_, bj, r2s = CONF.split(':'); B = json.load(open(bj)); P = np.array(B['P'], float)
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def pole(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
F = [pole(1), pole(-1)]
def best_fan(X, nrot=4000):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
    def val(V):
        cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((D2 * same).max()))
    Mx = rng.normal(size=(nrot, 4, 4)); Qs, Rs = np.linalg.qr(Mx); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    vals = np.array([val(V5 @ h.T) for h in H]); i0 = int(np.argmin(vals)); iu = np.triu_indices(4, 1)
    def f(w):
        A = np.zeros((4, 4)); A[iu] = w; return val(V5 @ (expm(A - A.T) @ H[i0]).T)
    res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 800, 'xatol': 1e-6, 'fatol': 1e-7})
    A = np.zeros((4, 4)); A[iu] = res.x; return V5 @ (expm(A - A.T) @ H[i0]).T, min(float(res.fun), float(vals.min()))
log = []
for rd in range(ROUNDS):
    fam = '%s_F%d.npy' % (OUTP, rd); np.save(fam, np.array(F)); out = '%s_X%d.json' % (OUTP, rd)
    nprev = len(json.load(open(START))['points'])
    env = dict(os.environ, FAMILY=fam, LNS='0', TRIALS='60', MAXSTALL='6', START=START, KEEPFIRST=str(nprev))
    p = subprocess.run([PY, 'Borsuk/agents/crux3/ub4x.py', CONF, '1', str(STEPS), str(seed * 100 + rd), out], capture_output=True, text=True, env=env)
    J = json.load(open(out)); pg = J['P_good']; X = np.array([[float(Fr(c)) for c in q] for q in J['points']])
    rec = {'round': rd, 'family': len(F), 'adversary_n': len(X), 'P_good_on_family': pg}; START = out
    if pg > 0:
        rec['verdict'] = 'NOT BLOCKED (adversary stalled)'; log.append(rec); print(json.dumps(rec), flush=True); break
    V, v = best_fan(X); rec['best_fan_for_X'] = round(v, 4); F.append(V); log.append(rec); print(json.dumps(rec), flush=True)
    if v >= 1: rec['verdict'] = 'X blocks every central fan?'; print(json.dumps(rec), flush=True); break
json.dump({'conf': CONF, 'log': log, 'family_size': len(F)}, open(OUTP + '_log.json', 'w'))
