#!/usr/bin/env python3
"""Verify: the complex projective plane X = {uu* : u in C^3, |u| = 1} in trace-one Hermitian 3x3 matrices (= R^8,
Frobenius metric, diam X = sqrt 2 exactly at orthogonal lines) splits into 9 parts of diameter < sqrt 2.
Certificate cp2_9part.npz: net Z (N lines, exact doubles), labels lab in 0..8, radii R, neighbour lists nb.
Part lam = union of the Fubini-Study Voronoi cells (w.r.t. the whole net) of the net points labelled lam; the parts cover CP^2.
Check 1 (cp2_vor.c, interval arithmetic): cell(p) lies in B_FS(p, rho_p) with tan^2 rho_p <= T_p = R_p^2/|z_p|^2.
Check 2 (exact integers): T_p < 1, and every same-label pair has d(p,q) + rho_p + rho_q < pi/2.
Hence z, w in one part have d_FS(z,w) < pi/2; parts are compact, so |P_z - P_w| < sqrt 2 uniformly on each part.
Usage (repo root): python3 Borsuk/certs/cp2_9part/check.py   (needs numpy, clang)"""
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, os, sys, json, time
here = os.path.dirname(os.path.abspath(__file__)); t0 = time.time()
D = np.load(os.path.join(here, 'cp2_9part.npz')); Z, R, nb, lab = D['Z'], D['R'], D['nb'], D['lab']; N, NB = nb.shape
exe = os.path.join((_paths_tmp()), 'cp2_vor_check')
subprocess.run(['clang', '-O2', '-o', exe, os.path.join(here, '..', '..', 'code', 'cp2_vor.c'), '-lm'], check=True)
zz = np.c_[Z.real[:, 0], Z.imag[:, 0], Z.real[:, 1], Z.imag[:, 1], Z.real[:, 2], Z.imag[:, 2]].astype(np.float64)
buf = bytearray(np.array([N, NB], np.int32).tobytes())
for p in range(N): buf += zz[p].tobytes() + np.float64(R[p]).tobytes() + nb[p].astype(np.int32).tobytes()
out = subprocess.run([exe], input=bytes(buf), capture_output=True, check=True).stdout.decode().split()
ok = np.array(out, np.int64).reshape(N, 3)[:, 0]
print(json.dumps({'points': N, 'labels': np.bincount(lab, minlength=9).tolist(), 'radii_certified': int(ok.sum()), 's': round(time.time() - t0, 1)}), flush=True)
assert ok.all() and R.min() > 0 and set(np.unique(lab)) <= set(range(9))
def ip(x):
    m, e = np.frexp(x); return int(m * (1 << 53)), int(e) - 53
comps = [[ip(zz[p, i]) for i in range(6)] for p in range(N)]
S = -min(e for c in comps for (m, e) in c if m != 0)
zi = [[(m << (e + S)) if m else 0 for (m, e) in c] for c in comps]
Rm = [ip(R[p]) for p in range(N)]; assert all(2 * e + 2 * S >= 0 for (m, e) in Rm)
Dn = [sum(v * v for v in zi[p]) for p in range(N)]; Un = [(m * m) << (2 * e + 2 * S) for (m, e) in Rm]
bad = 0; npairs = 0; worst = 0.0
for L in range(9):
    P = [int(p) for p in np.nonzero(lab == L)[0]]
    for i in range(len(P)):
        p = P[i]; a = zi[p]; Dp = Dn[p]; Up = Un[p]
        if not Up < Dp: bad += 1
        for j in range(i + 1, len(P)):
            q = P[j]; b = zi[q]; Dq = Dn[q]; Uq = Un[q]; npairs += 1
            re = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4] + a[5] * b[5]
            im = a[1] * b[0] - a[0] * b[1] + a[3] * b[2] - a[2] * b[3] + a[5] * b[4] - a[4] * b[5]
            X = re * re + im * im
            Lam = X * (Dp + Up) * (Dq + Uq) - (Up * Dq + Uq * Dp) * Dp * Dq
            if not (Up * Uq < Dp * Dq and Lam > 0 and Lam * Lam > 4 * Up * Uq * Dp ** 3 * Dq ** 3): bad += 1
# reported margin (floating point, informative only): largest d(p,q) + rho_p + rho_q over same-label pairs
rho = np.arctan(R / np.linalg.norm(Z, axis=1)); Zn = Z / np.linalg.norm(Z, axis=1, keepdims=True); th = 0.0
for L in range(9):
    P = np.nonzero(lab == L)[0]; G = np.arccos(np.clip(np.abs(Zn[P] @ Zn[P].conj().T), 0, 1)) + rho[P][:, None] + rho[P][None, :]
    np.fill_diagonal(G, 2 * rho[P]); th = max(th, float(G.max()))
print(json.dumps({'same_label_pairs': npairs, 'bad': bad, 'max_angle_sum': round(th, 6), 'part_diameter_bound': round(float(np.sqrt(2) * np.sin(th)), 6), 'VERIFIED': bad == 0, 's': round(time.time() - t0, 1)}))
sys.exit(0 if bad == 0 else 1)
