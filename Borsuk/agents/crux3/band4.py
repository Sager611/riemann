#!/usr/bin/env python3
"""band4.py (agent crux3): band CEGAR for a four-contact outer body (instance JSON as in beta5.py: r, centers, cuts).
Edges ONLY for pairs at distance in [T, 1] (one-sided unit band): a FIXED rule c : Omega -> {1..5} splits every admissible set
(finite, diam <= 1, contacts included, inside Omega) with margin 1 - T  <=>  c has no monochromatic pair at distance in [T, 1]
(every pair x, y in Omega with |x - y| <= 1 lies in the admissible set {q_1..q_4, x, y}).  So UNSAT of a finite sample = no fixed
rule with margin >= 1 - T (exact-able, cert4.py --band).  Samples: NRAY boundary points, NSUP support points, NINT interior points
of Omega with |x| >= SHELL (interior points matter: shrinking an over-unit pair can put it into the band).
SAT calls: kissat subprocess with --time.  Usage: band4.py INST NRAY NSUP NINT SEED T1,T2,... OUTPREFIX [TL_total_sec]"""
import os as _paths_os
from shutil import which as _paths_which
import sys, os, json, time, subprocess, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); r = inst['r']
NRAY, NSUP, NINT, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
thrs = [float(t) for t in sys.argv[6].split(',')]; OUTP = sys.argv[7]; TLTOT = float(sys.argv[8]) if len(sys.argv) > 8 else 7200
SHELL = float(os.environ.get('SHELL_R', '0.39')); KIS = os.environ.get('KISSAT', (_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')))
R = np.sqrt(r); rng = np.random.default_rng(seed)
P = np.array(inst['centers'], float)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
def smax(d):
    s = np.full(len(d), R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(np.maximum(dp * dp + 1 - p @ p, 0)))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return s
def unit(N): d = rng.normal(size=(N, 4)); return d / np.linalg.norm(d, axis=1, keepdims=True)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1), [c - n @ x for n, c in cuts]]
d = unit(NRAY); S = [d * smax(d)[:, None] * (1 - 1e-12)]
sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10: sup.append(res.x * (1 - 1e-12))
if sup: S.append(np.array(sup))
if NINT:
    d = unit(4 * NINT); sm = smax(d); ok = sm > SHELL; d, sm = d[ok][:NINT], sm[ok][:NINT]
    u = rng.uniform(0, 1, len(d)); s = (SHELL ** 4 + u * (sm ** 4 - SHELL ** 4)) ** 0.25      # density ~ s^3 on [SHELL, smax]
    S.append(d * s[:, None])
S = np.vstack(S)
if os.environ.get('SPHERE_ONLY', '0') == '1':        # keep only points of the circumsphere S(0, R) (restricted spherical problem)
    S = S[np.abs(np.sum(S * S, 1) - r) < 1e-9]
M = len(S); info = {'inst': sys.argv[1], 'nsamples': M, 'nint': NINT, 'shell': SHELL, 'seed': seed, 'sphere_only': os.environ.get('SPHERE_ONLY', '0')}
def band_edges(X, T):
    nn = np.sum(X * X, 1); D2 = nn[:, None] + nn[None] - 2 * X @ X.T
    iu = np.triu_indices(len(X), 1); v = D2[iu]; m = (v >= T * T) & (v <= 1.0)
    return iu[0][m], iu[1][m]
def colour(n, U, V, tl, tag):
    cnf = '%s_%s.cnf' % (OUTP, tag); var = lambda a, c: 5 * int(a) + c + 1
    with open(cnf, 'w') as f:
        f.write('p cnf %d %d\n' % (5 * n, n + 5 * len(U) + (2 if len(U) else 0)))
        for a in range(n): f.write(' '.join(str(var(a, c)) for c in range(5)) + ' 0\n')
        for a, b in zip(U.tolist(), V.tolist()):
            for c in range(5): f.write('%d %d 0\n' % (-var(a, c), -var(b, c)))
        if len(U): f.write('%d 0\n%d 0\n' % (var(U[0], 0), var(V[0], 1)))
    p = subprocess.run([KIS, '-q', '--time=%d' % max(10, int(tl)), cnf], capture_output=True, text=True); os.remove(cnf)
    if p.returncode == 20: return 'UNSAT', None
    if p.returncode != 10: return 'TIME', None
    lits = set(int(t) for l in p.stdout.splitlines() if l.startswith('v') for t in l[1:].split() if int(t) > 0)
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in lits) for a in range(n)])
def cegar(T, TL, B=200):
    t0 = time.time(); Y = list(rng.choice(M, min(400, M), replace=False)); rnd = 0
    while time.time() - t0 < TL:
        X = S[Y]; U, V = band_edges(X, T); rnd += 1
        st, col = colour(len(X), U, V, max(60, TL - (time.time() - t0)), 'T%s' % T)
        if st != 'SAT': return st, len(X), X, None
        fail = []; Yset = set(int(q) for q in Y); Z = [X]; zc = [col]; Zarr = np.array(X); zarr = np.array(col)
        for i in rng.permutation(M):
            if int(i) in Yset: continue
            d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(zarr[(d2 >= T * T) & (d2 <= 1.0)].tolist())
            okc = [c for c in range(5) if c not in bad]
            if okc: Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, okc[0]]
            else: fail.append(int(i))
        print(json.dumps({'T': T, 'round': rnd, 'n': len(Y), 'fail': len(fail), 'sec': round(time.time() - t0)}), flush=True)
        if not fail: return 'COL', len(Y), Zarr, zarr
        Y.extend(fail[:B])
    return 'TIME', len(Y), S[Y], None
for T in thrs:
    st, n, X, col = cegar(T, TLTOT)
    print(json.dumps(dict(info, T=T, res=st, n=n)), flush=True)
    if st == 'UNSAT': np.save('%s_unsat_%s.npy' % (OUTP, T), X)
    if st == 'COL': np.save('%s_col_%s.npy' % (OUTP, T), np.c_[X, col])
