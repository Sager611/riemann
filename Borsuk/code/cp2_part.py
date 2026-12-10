#!/usr/bin/env python3
"""H-equivariant 9-part partition of CP^2 with positive margin (numerical stage; certification: cp2_vor.c + cp2_part_check.py).
1. H-invariant greedy net (H = <X, Z>, Weyl-Heisenberg, permutes the Hesse SIC regularly).
2. Voronoi cell radii from the convex gnomonic picture: with z = p + v, v orthogonal to p, the cell of p is
   {v : |<p,q> + <v,q>| <= 1 for all q}, a convex set; its extent along a ray v = t u is min_q t_q(u) (closed form);
   radius = max over directions (random + hill climbing), using the NB nearest net points (a superset of the cell).
3. SAT: A_0 = net points (overlap with s0 >= T0), one or more per H-orbit, no pair with d(p,q) + rho_p + rho_q > pi/2 - SLACK.
   Labels: net point (j, k) -> k - h_j (H = Z_3^2 projectively).  Saves [local file]<NORB>_<SEED>.npz.
Usage: cp2_part.py NORB T0 SLACK NB NDIR TL SEED"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, time, os, subprocess, tempfile
NORB, T0, SLACK, NB, NDIR, TL, seed = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
w = np.exp(2j * np.pi / 3)
Xm = np.roll(np.eye(3), 1, axis=0); Zm = np.diag([1, w, w * w])
G = [np.linalg.matrix_power(Xm, a) @ np.linalg.matrix_power(Zm, b) for a in range(3) for b in range(3)]
s0 = np.array([0, 1, -1]) / np.sqrt(2)
rng = np.random.default_rng(seed); N = 9 * NORB; t0 = time.time()
def rnd(m):
    z = rng.normal(size=(m, 3)) + 1j * rng.normal(size=(m, 3)); return z / np.linalg.norm(z, axis=1, keepdims=True)
pool = rnd(60 * NORB); best = np.zeros(len(pool)); Z = []
for t in range(NORB):
    i = int(np.argmin(best)) if t else 0; z = pool[i]; orb = np.array([g @ z for g in G]); Z.append(orb)
    best = np.maximum(best, np.abs(pool @ orb.conj().T).max(1))
Z = np.concatenate(Z); Z /= np.linalg.norm(Z, axis=1, keepdims=True); del pool
# neighbours
nb = np.zeros((N, NB), np.int32)
Zh = Z.conj().T.astype(np.complex64)
for a in range(0, N, 100):
    O = np.abs(Z[a:a + 100].astype(np.complex64) @ Zh); O[np.arange(len(O)), np.arange(a, a + len(O))] = -1
    nb[a:a + 100] = np.argpartition(-O, NB, axis=1)[:, :NB]
del Zh
def basis(p):
    # orthonormal basis of p-perp
    a = np.array([-np.conj(p[1]), np.conj(p[0]), 0]) if abs(p[0]) + abs(p[1]) > 0.3 else np.array([0, -np.conj(p[2]), np.conj(p[1])])
    a = a / np.linalg.norm(a); b = np.conj(np.cross(p, a)); b = b / np.linalg.norm(b)
    return a, b
def extent(c, beta, U):
    # U: (m,2) complex unit directions in s-coords; c: (nq,), beta: (nq,2) with beta[q,k] = <b_k, q>
    al = U @ beta.T  # (m, nq): alpha_q(u) = sum_k u_k beta_qk
    A = np.abs(al) ** 2; B = (np.conj(c)[None, :] * al).real; C = 1 - np.abs(c) ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        t = np.where(A > 1e-30, (-B + np.sqrt(B * B + A * C[None, :])) / A, np.inf)
    return t.min(1)
def unitdirs(m):
    u = rng.normal(size=(m, 2)) + 1j * rng.normal(size=(m, 2)); return u / np.linalg.norm(u, axis=1, keepdims=True)
rt = np.zeros(N); U0 = unitdirs(NDIR)
for p in range(N):
    a, b = basis(Z[p]); Q = Z[nb[p]]; c = Q.conj() @ Z[p]  # c_q = <p, q> = sum p_i conj(q_i)
    beta = np.stack([Q.conj() @ a, Q.conj() @ b], 1)
    e = extent(c, beta, U0); top = U0[np.argsort(-e)[:8]]; bestv = e.max()
    for it in range(40):
        sc = 0.3 * 0.9 ** it
        cand = top[:, None, :] + sc * (rng.normal(size=(8, 6, 2)) + 1j * rng.normal(size=(8, 6, 2)))
        cand = cand.reshape(-1, 2); cand /= np.linalg.norm(cand, axis=1, keepdims=True)
        ec = extent(c, beta, cand); allc = np.concatenate([top, cand]); alle = np.concatenate([extent(c, beta, top), ec])
        o = np.argsort(-alle)[:8]; top = allc[o]; bestv = max(bestv, alle[o[0]])
    rt[p] = bestv
rho = np.arctan(rt)
info = {'norb': NORB, 'N': N, 'rho_max': round(float(rho.max()), 4), 'rho_med': round(float(np.median(rho)), 4), 'radii_s': round(time.time() - t0, 1)}
print(json.dumps(info), flush=True)
ov = np.abs(Z @ s0.conj()) ** 2; cand = np.nonzero(ov >= T0)[0]; C = len(cand); idx = -np.ones(N, np.int64); idx[cand] = np.arange(C)
orbits = [[int(idx[9 * j + g]) + 1 for g in range(9) if idx[9 * j + g] >= 0] for j in range(NORB)]
Zc = Z[cand]; rc = rho[cand]; U = []; V = []
for a in range(0, C, 128):
    O = np.abs(Zc[a:a + 128] @ Zc.conj().T); th = np.sin(np.minimum(rc[a:a + 128, None] + rc[None, :] + SLACK, np.pi / 2))
    ii, jj = np.nonzero(O < th); m = jj > ii + a; U.append(ii[m] + a); V.append(jj[m])
U = np.concatenate(U); V = np.concatenate(V)
print(json.dumps({'cand': C, 'empty_orbits': sum(1 for o in orbits if not o), 'edges': int(len(U))}), flush=True)
fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
with open(fn, 'w') as f:
    f.write('p cnf %d %d\n' % (C, NORB + len(U)))
    for o in orbits: f.write(' '.join(map(str, o)) + ' 0\n')
    np.savetxt(f, np.c_[-(U + 1), -(V + 1), np.zeros(len(U), np.int64)], fmt='%d')
t1 = time.time()
try:
    pr = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=TL); rcode = pr.returncode; out = pr.stdout
except subprocess.TimeoutExpired: rcode = -1; out = ''
(os.path.exists(fn) and os.remove(fn))
res = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rcode, 'ERR%d' % rcode)
print(json.dumps({'result': res, 'sat_s': round(time.time() - t1, 1)}), flush=True)
if res == 'SAT':
    lits = [int(x) for l in out.split('\n') if l.startswith('v') for x in l.split()[1:]]
    A0 = cand[[l - 1 for l in lits if l > 0]]
    h = -np.ones(NORB, np.int64)
    for q in A0:
        j, g = divmod(int(q), 9)
        if h[j] < 0: h[j] = g
    J, K = np.divmod(np.arange(N), 9); ka, kb = np.divmod(K, 3); ha, hb = np.divmod(h[J], 3); lab = 3 * ((ka - ha) % 3) + (kb - hb) % 3
    np.savez((_paths_os.environ.get('RIEMANN_PATH_0DD7C95BDE', 'input-0dd7c95bde-%d-%d')) % (NORB, seed), Z=Z, rt=rt, rho=rho, nb=nb, A0=A0, lab=lab, slack=SLACK)
    print(json.dumps({'A0': len(A0), 'ov_min': round(float(ov[A0].min()), 4)}), flush=True)
