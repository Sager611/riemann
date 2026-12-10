#!/usr/bin/env python3
"""sepcert.py (agent crux3): EXACT certificate of the separation on a fixed-rule obstruction at crux4.  Pool = the exact points of a
cert4.py band certificate (integer numerators over Dn) plus the four exact contacts q_i = (±1/3, ±1/3, ±1/3, 0).  Fans: NF explicit
5-cone partitions with RATIONAL directions (Haar rotations of the regular simplex directions, seed SEED, rounded to denominator 10^9;
any five directions give a partition into the closed cones C_k = {z : <z, v_k> ≥ <z, v_j> ∀ j}).  Exact integer arithmetic throughout.
CNF: x_i = point i chosen (contacts forced); ¬x_i ∨ ¬x_j when |p_i − p_j|² > 1 (so a model is an admissible subset: diameter ≤ 1);
pair variables y_ij ⇒ x_i, x_j for pairs with t² ≤ |p_i − p_j|² ≤ 1; for each fan f the clause ∨ y_ij over pairs lying in one CLOSED
cone of f.  UNSAT ⇒ every admissible subset S of the pool is split by one of the NF fans with every part of diameter < t (margin > 1 − t).
kissat + drat-trim.  Usage: sepcert.py BAND.json t_num t_den NF SEED OUTPREFIX"""
import os as _paths_os
from shutil import which as _paths_which
import sys, json, hashlib, subprocess, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); tn, td, NF, seed, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
Dn = int(J['Dn']); pts = [list(map(int, p)) for p in J['points']]
c = Dn // 3; assert c * 3 == Dn
Q = [[c, c, c, 0], [c, -c, -c, 0], [-c, c, -c, 0], [-c, -c, c, 0]]
D2 = Dn * Dn; R2n = Dn * Dn // 3                        # R^2 = 1/3 in units of Dn^2 (exact since Dn divisible by 3)
cand = [p for p in pts if p not in Q]
ok = [p for p in cand if sum(a * a for a in p) < R2n and all(sum((a - b) ** 2 for a, b in zip(p, q)) <= D2 for q in Q)]
P = Q + ok; n = len(P); dropped = len(cand) - len(ok)
inc, far = [], []
for i in range(n):
    pi = P[i]
    for j in range(i + 1, n):
        d = sum((a - b) ** 2 for a, b in zip(pi, P[j]))
        if d > D2: inc.append((i, j))
        elif d * td * td >= tn * tn * D2: far.append((i, j))
rng = np.random.default_rng(seed); s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NF, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DV = 10 ** 9; FANS = [[[int(round(x * DV)) for x in v] for v in (V5 @ h.T)] for h in H]
farI = np.array([i for i, _ in far]); farJ = np.array([j for _, j in far])
blocks = []
for V in FANS:
    S = [[sum(a * b for a, b in zip(p, v)) for v in V] for p in P]          # exact integers
    MX = [max(s) for s in S]; memb = np.array([[S[i][k] == MX[i] for k in range(5)] for i in range(n)])   # closed-cone membership
    common = (memb[farI] & memb[farJ]).any(1); blocks.append(np.flatnonzero(common))
x = lambda i: i + 1; y = lambda p: n + 1 + p
cl = [[x(i)] for i in range(4)] + [[-x(i), -x(j)] for i, j in inc]
for p, (i, j) in enumerate(far): cl += [[-y(p), x(i)], [-y(p), x(j)]]
for b in blocks: cl.append([y(int(p)) for p in b] if len(b) else [-x(0)])
txt = 'p cnf %d %d\n' % (n + len(far), len(cl)) + ''.join(' '.join(map(str, c_)) + ' 0\n' for c_ in cl)
open(OUT + '.cnf', 'w').write(txt); json.dump({'fans_rational_directions_den_1e9': FANS, 'seed': seed}, open(OUT + '_fans.json', 'w'))
KIS = (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')); DT = (_paths_os.environ.get('DRAT_TRIM', _paths_which('drat-trim') or 'drat-trim'))
rk = subprocess.run([KIS, '-q', OUT + '.cnf', OUT + '.drat', '--no-binary'], capture_output=True, text=True).returncode
dt = subprocess.run([DT, OUT + '.cnf', OUT + '.drat'], capture_output=True, text=True).stdout if rk == 20 else ''
res = {'claim': 'every admissible subset (diameter <= 1, contacts included) of the pool is split by one of the NF rational fans into parts of diameter < t',
       'pool': n, 'dropped_outside_Omega': dropped, 't': '%d/%d' % (tn, td), 'NF': NF, 'seed': seed, 'incompatible_pairs': len(inc), 'far_pairs': len(far), 'cnf_sha256': hashlib.sha256(txt.encode()).hexdigest(),
       'kissat_rc': rk, 'drat_trim': 's VERIFIED' if 's VERIFIED' in dt else dt[-300:]}
json.dump(res, open(OUT + '.json', 'w')); print(json.dumps(res), flush=True)
