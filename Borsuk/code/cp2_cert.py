#!/usr/bin/env python3
"""Rigorous 9-part Borsuk partition of the CP^2 projector set in trace-one Herm_3 = R^8 (H-equivariant ansatz).
Input: net + neighbours + radius estimates from cp2_part.py (npz).
1. cp2_vor (interval arithmetic) certifies Voronoi cell radii: cell(p) in B_FS(p, rho_p), tan^2 rho_p <= T_p = R_p^2/|z_p|^2,
   margins escalate per point until certified (4 parallel processes).
2. SAT (kissat): A_0 = candidate net points (|<p,s0>|^2 >= T0) meeting every H-orbit, no pair with d + rho_p + rho_q >= pi/2 - 1e-9.
   Label of net point (j,k) = k - h_j in H = Z_3^2.
3. Exact integer check of every same-label pair: d(p,q) + rho_p + rho_q < pi/2 (see cp2_part_check.py for the algebra).
Parts A_lam = union of Voronoi cells of label-lam points cover CP^2; z, w in one part have d(z,w) < pi/2, so every part
has projector diameter < sqrt 2.  Writes [local file]<tag>.npz.  Usage: cp2_cert.py NPZ T0 TL TAG [SLACK]"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, subprocess, time, os, tempfile
src, T0, TL, tag = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
SLACK = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-9
D = np.load(src); Z, nb = D['Z'], D['nb']; N, NB = nb.shape; NORB = N // 9; t0 = time.time()
rt = D['rt'] if 'rt' in D.files else None
zz = np.c_[Z.real[:, 0], Z.imag[:, 0], Z.real[:, 1], Z.imag[:, 1], Z.real[:, 2], Z.imag[:, 2]].astype(np.float64)
nrm = np.linalg.norm(Z, axis=1)
def run_vor(Rfull):
    buf = bytearray(np.array([N, NB], np.int32).tobytes())
    for p in range(N): buf += zz[p].tobytes() + np.float64(Rfull[p]).tobytes() + nb[p].astype(np.int32).tobytes()
    return bytes(buf)
R = D['R'].copy() if 'R' in D.files else np.full(N, np.nan); todo = np.nonzero(np.isnan(R))[0]; stats = []
for m in [1.01, 1.03, 1.1, 1.3, 2.0, 4.0]:
    if len(todo) == 0: break
    parts = np.array_split(todo, 4); procs = []
    for part in parts:
        Rf = np.zeros(N); Rf[part] = rt[part] * m * nrm[part]
        fd, fn = tempfile.mkstemp(suffix='.bin', dir=(_paths_tmp())); os.close(fd); open(fn, 'wb').write(run_vor(Rf))
        procs.append((part, Rf, fn, subprocess.Popen((_paths_os.environ.get('RIEMANN_PATH_F952B302CF', 'input-f952b302cf') + ' < ') + fn, shell=True, stdout=subprocess.PIPE)))
    new = []
    for part, Rf, fn, pr in procs:
        out = pr.communicate()[0].decode().split('\n'); (os.path.exists(fn) and os.remove(fn))
        res = np.array([[int(v) for v in l.split()] for l in out if l.strip()])
        for p in part:
            if res[p, 0] == 1: R[p] = Rf[p]
            else: new.append(p)
    stats.append({'margin': m, 'tried': int(len(todo)), 'failed': len(new)}); todo = np.array(new, np.int64)
    print(json.dumps(stats[-1] | {'s': round(time.time() - t0, 1)}), flush=True)
if len(todo): print(json.dumps({'uncertified': int(len(todo))})); sys.exit(1)
np.savez((_paths_os.environ.get('RIEMANN_PATH_81A2EFD308', 'input-81a2efd308-%s')) % tag, Z=Z, nb=nb, R=R)
# a certified radius bound stays valid when enlarged: use the orbit maximum (labels are H-translates of A_0)
R = np.repeat(R.reshape(NORB, 9).max(1), 9)
rho = np.arctan(R / nrm) * (1 + 1e-12)
s0 = np.array([0, 1, -1]) / np.sqrt(2); ov = np.abs(Z @ s0.conj()) ** 2 / nrm ** 2
cand = np.nonzero(ov >= T0)[0]; C = len(cand); idx = -np.ones(N, np.int64); idx[cand] = np.arange(C)
orbits = [[int(idx[9 * j + g]) + 1 for g in range(9) if idx[9 * j + g] >= 0] for j in range(NORB)]
Zc = Z[cand] / nrm[cand, None]; rc = rho[cand]; U = []; V = []
for a in range(0, C, 128):
    O = np.abs(Zc[a:a + 128] @ Zc.conj().T); th = np.sin(np.minimum(rc[a:a + 128, None] + rc[None, :] + SLACK, np.pi / 2))
    ii, jj = np.nonzero(O <= th); m_ = jj > ii + a; U.append(ii[m_] + a); V.append(jj[m_])
U = np.concatenate(U); V = np.concatenate(V)
print(json.dumps({'rho_max': round(float(rho.max()), 5), 'rho_med': round(float(np.median(rho)), 5), 'cand': C, 'empty_orbits': sum(1 for o in orbits if not o), 'edges': int(len(U))}), flush=True)
fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
with open(fn, 'w') as f:
    f.write('p cnf %d %d\n' % (C, NORB + len(U)))
    for o in orbits: f.write(' '.join(map(str, o)) + ' 0\n')
    np.savetxt(f, np.c_[-(U + 1), -(V + 1), np.zeros(len(U), np.int64)], fmt='%d')
try:
    pr = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=TL); rcode = pr.returncode; out = pr.stdout
except subprocess.TimeoutExpired: rcode = -1; out = ''
(os.path.exists(fn) and os.remove(fn))
res = {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rcode, 'ERR%d' % rcode); print(json.dumps({'sat': res, 's': round(time.time() - t0, 1)}), flush=True)
if res != 'SAT': sys.exit(2)
lits = [int(x) for l in out.split('\n') if l.startswith('v') for x in l.split()[1:]]
A0 = cand[[l - 1 for l in lits if l > 0]]; h = -np.ones(NORB, np.int64)
for q in A0:
    j, g = divmod(int(q), 9)
    if h[j] < 0: h[j] = g
J, K = np.divmod(np.arange(N), 9); ka, kb = np.divmod(K, 3); ha, hb = np.divmod(h[J], 3); lab = 3 * ((ka - ha) % 3) + (kb - hb) % 3
np.savez((_paths_os.environ.get('RIEMANN_PATH_644A522529', 'input-644a522529-%s')) % tag, Z=Z, R=R, nb=nb, lab=lab, A0=A0)
# exact integer pair check
def ip(x):
    m, e = np.frexp(x); return int(m * (1 << 53)), int(e) - 53   # x = M * 2^E exactly
comps = [[ip(zz[p, i]) for i in range(6)] for p in range(N)]
emin = min(e for c in comps for (m, e) in c if m != 0); S = -emin
zi = [[(m << (e + S)) if m != 0 else 0 for (m, e) in c] for c in comps]
Rm = [ip(R[p]) for p in range(N)]
Dn = [sum(v * v for v in zi[p]) for p in range(N)]
Un = [(Rm[p][0] * Rm[p][0]) << (2 * Rm[p][1] + 2 * S) if 2 * Rm[p][1] + 2 * S >= 0 else None for p in range(N)]
assert all(u is not None for u in Un)
bad = 0; npairs = 0
for L_ in range(9):
    P = [int(p) for p in np.nonzero(lab == L_)[0]]
    for ii in range(len(P)):
        p = P[ii]; a = zi[p]; Dp = Dn[p]; Up = Un[p]
        if not Up < Dp: bad += 1
        for jj in range(ii + 1, len(P)):
            q = P[jj]; b = zi[q]; Dq = Dn[q]; Uq = Un[q]; npairs += 1
            re = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4] + a[5] * b[5]
            im = a[1] * b[0] - a[0] * b[1] + a[3] * b[2] - a[2] * b[3] + a[5] * b[4] - a[4] * b[5]
            X = re * re + im * im
            Lam = X * (Dp + Up) * (Dq + Uq) - (Up * Dq + Uq * Dp) * Dp * Dq
            if not (Up * Uq < Dp * Dq and Lam > 0 and Lam * Lam > 4 * Up * Uq * Dp ** 3 * Dq ** 3): bad += 1
print(json.dumps({'pairs': npairs, 'bad': bad, 'CERTIFIED': bad == 0, 's': round(time.time() - t0, 1)}), flush=True)
