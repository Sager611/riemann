#!/usr/bin/env python3
"""H-equivariant 9-cover test for CP^2.  H = <X, Z> (Weyl-Heisenberg, order 9 projectively) permutes the Hesse SIC
{X^a Z^b s0} regularly.  An H-equivariant closed cover A_{g} = g A_0 needs ONE closed set A_0 without orthogonal pairs whose
nine H-translates cover CP^2.  Discretised: H-invariant greedy net, local cell radii rho_p (estimated from a test pool,
inflated by INFL); A_0 = set of net points (+ their cells) with |<p,s0>|^2 >= T0, meeting every H-orbit, containing no
pair with d(p,q) + rho_p + rho_q > pi/2.  SAT => a 9-part Borsuk partition of the CP^2 projector set (if radii are true).
Usage: cp2_equiv.py NORB T0 INFL TL SEED [PM]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, time, os, subprocess, tempfile
NORB, T0, INFL, TL, seed = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
PM = int(sys.argv[6]) if len(sys.argv) > 6 else 20
w = np.exp(2j * np.pi / 3)
Xm = np.roll(np.eye(3), 1, axis=0); Zm = np.diag([1, w, w * w])
G = [np.linalg.matrix_power(Xm, a) @ np.linalg.matrix_power(Zm, b) for a in range(3) for b in range(3)]
s0 = np.array([0, 1, -1]) / np.sqrt(2)
rng = np.random.default_rng(seed); N = 9 * NORB; t0 = time.time()
def rnd(m):
    z = rng.normal(size=(m, 3)) + 1j * rng.normal(size=(m, 3)); return z / np.linalg.norm(z, axis=1, keepdims=True)
pool = rnd(PM * NORB * 3); best = np.zeros(len(pool)); Z = []
for t in range(NORB):
    i = int(np.argmin(best)) if t else 0; z = pool[i]; orb = np.array([g @ z for g in G]); Z.append(orb)
    best = np.maximum(best, np.abs(pool @ orb.conj().T).max(1))
Z = np.concatenate(Z)  # row 9*j + g = G[g] z_j
test = rnd(PM * N // 2); rho = np.zeros(N); Zh = Z.conj().T.astype(np.complex64)
for a in range(0, len(test), 200):
    O = np.abs(test[a:a + 200].astype(np.complex64) @ Zh); j = O.argmax(1); np.maximum.at(rho, j, np.arccos(np.clip(O[np.arange(len(j)), j].astype(np.float64), 0, 1)))
del test, Zh
rho *= INFL
ov = np.abs(Z @ s0.conj()) ** 2; cand = np.nonzero(ov >= T0)[0]; C = len(cand); idx = -np.ones(N, np.int64); idx[cand] = np.arange(C)
orbits = [[int(idx[9 * j + g]) + 1 for g in range(9) if idx[9 * j + g] >= 0] for j in range(NORB)]
empty = sum(1 for o in orbits if not o)
Zc = Z[cand]; rc = rho[cand]; U = []; V = []
for a in range(0, C, 512):
    O = np.abs(Zc[a:a + 512] @ Zc.conj().T); th = np.sin(np.minimum(rc[a:a + 512, None] + rc[None, :], np.pi / 2))
    ii, jj = np.nonzero(O < th); m = jj > ii + a; U.append(ii[m] + a); V.append(jj[m])
U = np.concatenate(U); V = np.concatenate(V)
info = {'norb': NORB, 'N': N, 'T0': T0, 'infl': INFL, 'rho_max': round(float(rho.max()), 4), 'rho_med': round(float(np.median(rho)), 4),
        'cand': C, 'empty_orbits': empty, 'edges': int(len(U)), 'prep_s': round(time.time() - t0, 1)}
print(json.dumps(info), flush=True)
if empty: sys.exit(0)
fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
with open(fn, 'w') as f:
    f.write('p cnf %d %d\n' % (C, NORB + len(U)))
    for o in orbits: f.write(' '.join(map(str, o)) + ' 0\n')
    np.savetxt(f, np.c_[-(U + 1), -(V + 1), np.zeros(len(U), np.int64)], fmt='%d')
t1 = time.time()
try:
    p = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=TL); rcode = p.returncode; out = p.stdout
except subprocess.TimeoutExpired: rcode = -1; out = ''
(os.path.exists(fn) and os.remove(fn))
res = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rcode, 'ERR%d' % rcode)
print(json.dumps({'result': res, 'sat_s': round(time.time() - t1, 1)}), flush=True)
if res == 'SAT':
    lits = [int(x) for l in out.split('\n') if l.startswith('v') for x in l.split()[1:]]
    A0 = cand[[l - 1 for l in lits if l > 0]]
    np.savez((_paths_os.environ.get('RIEMANN_PATH_DB247CBBB0', 'input-db247cbbb0-%d-%d-%s')) % (NORB, seed, INFL), Z=Z, rho=rho, A0=A0, infl=INFL)
    print(json.dumps({'A0': len(A0), 'ov_min': round(float(ov[A0].min()), 4)}), flush=True)
