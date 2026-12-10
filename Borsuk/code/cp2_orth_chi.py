#!/usr/bin/env python3
"""Chromatic number of exact orthogonality graphs on lines of C^3 spanned by vectors with Z[omega] entries of small norm.
A finite subset of CP^2 is a Borsuk counterexample in R^8 iff its orthogonality graph (its diameter graph, if it has an
orthogonal pair) is not 9-colourable.  Usage: cp2_orth_chi.py MAXNORM KMIN KMAX TL"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, os, subprocess, tempfile, json, time, itertools
MAXN, KMIN, KMAX, TL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
# Z[w] element a + b w, w = exp(2 pi i/3); norm a^2 - ab + b^2
R = range(-3, 4)
vals = sorted({(a, b) for a in R for b in R if a * a - a * b + b * b <= MAXN})
w = np.exp(2j * np.pi / 3)
def cval(e): return e[0] + e[1] * w
vecs = []; seen = set()
for t in itertools.product(vals, repeat=3):
    if all(e == (0, 0) for e in t): continue
    z = np.array([cval(e) for e in t]); k = int(np.nonzero(np.abs(z) > 1e-9)[0][0]); z = z / z[k] * abs(z[k]); z = z / np.linalg.norm(z)
    key = tuple(np.round(np.r_[z.real, z.imag], 7))
    if key in seen: continue
    seen.add(key); vecs.append(t)
n = len(vecs); A = np.array([[e[0] for e in t] for t in vecs], np.int64); B = np.array([[e[1] for e in t] for t in vecs], np.int64)
# <u,v> = sum u_i conj(v_i); conj(c + d w) = (c - d) - d w; (a + b w)(p + q w) = (a p - b q) + (a q + b p - b q) w
P = A - B; Q = -B
re = np.zeros((n, n), np.int64); im = np.zeros((n, n), np.int64)
for i in range(3):
    a = A[:, i][:, None]; b = B[:, i][:, None]; p = P[:, i][None, :]; q = Q[:, i][None, :]
    re += a * p - b * q; im += a * q + b * p - b * q
orth = (re == 0) & (im == 0); np.fill_diagonal(orth, False)
ii, jj = np.nonzero(np.triu(orth, 1)); deg = orth.sum(1)
tri = int(np.trace(np.linalg.matrix_power(orth.astype(np.int64), 3)) // 6) if n <= 3000 else -1
print(json.dumps({'maxnorm': MAXN, 'lines': n, 'edges': int(len(ii)), 'deg_min': int(deg.min()), 'deg_max': int(deg.max()), 'triangles': tri}), flush=True)
def kcol(K):
    fd, fn = tempfile.mkstemp(suffix='.cnf', dir=(_paths_tmp())); os.close(fd)
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (K * n, n + K * len(ii) + 1))
        base = (K * np.arange(n))[:, None] + np.arange(1, K + 1)[None, :]; np.savetxt(f, np.c_[base, np.zeros(n, np.int64)], fmt='%d')
        for c in range(K): np.savetxt(f, np.c_[-(K * ii + c + 1), -(K * jj + c + 1), np.zeros(len(ii), np.int64)], fmt='%d')
        # symmetry breaking: first edge's endpoints get colours 1, 2
        f.write('%d 0\n' % (K * ii[0] + 1) if len(ii) else '1 0\n')
    t0 = time.time()
    try: rc = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=TL).returncode
    except subprocess.TimeoutExpired: rc = -1
    (os.path.exists(fn) and os.remove(fn))
    return {10: 'SAT', 20: 'UNSAT', -1: 'TIME'}.get(rc, 'ERR%d' % rc), round(time.time() - t0, 1)
for K in range(KMIN, KMAX + 1):
    r, s = kcol(K); print(json.dumps({'K': K, 'result': r, 'sec': s}), flush=True)
    if r == 'SAT': break
