#!/usr/bin/env python3
"""snap7 cert8: EXACT certificate for a lower bound t(J) >= T (best 8-colouring margin) of a finite set J in R^7 with M contacts
forming a regular simplex centred at 0 on the sphere of squared radius r (row M: J's smallest ball is B(0, sqrt r), m(J) = M).
Input: float set X.npy from cegar8.py (contacts first, = sqrt(r) * simplex_dirs(M) in coordinates 0..M-2, zero elsewhere).
Exact model: basis p_1..p_{M-1} (contacts) + orthonormal e_{M-1}..e_6; Gram <p_i,p_i> = r, <p_i,p_j> = r - s^2/2 with
s^2 = 2rM/(M-1) (side^2 of the contact simplex). Non-contact points: shrunk towards 0 by 1 - 1e-9, then rounded to the grid 1e-12
(rational coordinates). Exact integer checks: |x|^2 <= r (contacts = r, others < r), |x - y|^2 <= 1 for all pairs, some pair = 1.
Far graph G at T2 (rational): pairs with |x - y|^2 >= T2. Claim: G is not 8-colourable (=> every closed 8-cover of J has a part
of diameter >= sqrt(T2), i.e. t(J) >= sqrt(T2)). Certificate: kissat DRAT proof checked by drat-trim on a vertex core.
Usage: cert8.py build X.npy r_num/r_den M t_level OUT.json [--core]      (t_level: float CEGAR level; T2 = min exact |x-y|^2
          over pairs with exact |x-y|^2 >= t_level^2 - 1e-8)
       cert8.py check OUT.json        (independent recomputation from the stored exact data + DRAT check)"""
import sys, json, os, subprocess, hashlib, time
from fractions import Fraction as F
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
KISSAT = os.path.join(ROOT, '.scratch/tools/kissat/build/kissat'); DRAT = os.path.join(ROOT, '.scratch/tools/drat-trim/drat-trim')
K = 8; DIM = 7; Q = 10 ** 12

def gram(r, M):
    s2 = 2 * r * M / (M - 1); off = r - s2 / 2
    return [[r if i == j else off for j in range(M - 1)] for i in range(M - 1)], s2
def common_den(G):
    from math import lcm
    d = 1
    for row in G:
        for x in row: d = lcm(d, x.denominator)
    return d, [[int(x * d) for x in row] for row in G]
def sq_int(a, g, Gn, Gd):
    """(a^T Gn a + Gd g^T g) for integer vectors: |x|^2 * Gd * Q^2"""
    n = len(a); s = 0
    for i in range(n):
        ai = a[i]
        if ai:
            row = Gn[i]; s += ai * sum(row[j] * a[j] for j in range(n))
    return s + Gd * sum(x * x for x in g)

def exact_checks(pts, r, M):
    """pts: list of (a, g) integer vectors (coordinates * Q). Returns (Gn, Gd, D2int dict-free matrix list, ok, msgs)."""
    G, s2 = gram(r, M); Gd, Gn = common_den(G); N = len(pts); msgs = []; ok = True
    scale = Gd * Q * Q                                      # |x|^2 = sq_int / scale
    rn, rd = r.numerator, r.denominator
    for i, (a, g) in enumerate(pts):
        v = sq_int(a, g, Gn, Gd)
        if i < M:
            if v * rd != rn * scale: ok = False; msgs.append('contact %d not on sphere' % i)
        elif not (v * rd < rn * scale): ok = False; msgs.append('point %d not strictly inside' % i)
    D2 = [[0] * N for _ in range(N)]; unit = 0
    for i in range(N):
        ai, gi = pts[i]
        for j in range(i + 1, N):
            aj, gj = pts[j]
            v = sq_int([x - y for x, y in zip(ai, aj)], [x - y for x, y in zip(gi, gj)], Gn, Gd)
            D2[i][j] = D2[j][i] = v
            if v > scale: ok = False; msgs.append('pair %d %d exceeds 1' % (i, j))
            if v == scale: unit += 1
    if unit == 0: ok = False; msgs.append('no unit pair')
    # contacts: affinely independent regular simplex centred at 0 by construction (Gram); sum of contacts = 0:
    sa = [sum(pts[i][0][k] for i in range(M)) for k in range(M - 1)]; sg = [sum(pts[i][1][k] for i in range(M)) for k in range(DIM - M + 1)]
    if any(sa) or any(sg): ok = False; msgs.append('contacts not centred')
    return Gn, Gd, scale, D2, ok, msgs, unit

def write_cnf(path, verts, M, edges):
    idx = {v: i for i, v in enumerate(verts)}; var = lambda i, c: i * K + c + 1
    cl = []
    for i, v in enumerate(verts):
        if v < M: cl.append([var(i, v)])
        else: cl.append([var(i, c) for c in range(K)])
    for (u, v) in edges:
        if u in idx and v in idx:
            for c in range(K): cl.append([-var(idx[u], c), -var(idx[v], c)])
    with open(path, 'w') as f:
        f.write('p cnf %d %d\n' % (len(verts) * K, len(cl)))
        for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
    return len(cl)

def drat_check(cnf, proof, tlimit=20000):
    t0 = time.time()
    rk = subprocess.run([KISSAT, '-q', cnf, proof], capture_output=True, text=True)
    ks = 'UNSAT' if rk.returncode == 20 else ('SAT' if rk.returncode == 10 else 'rc%d' % rk.returncode)
    t1 = time.time()
    if ks != 'UNSAT': return ks, None, t1 - t0, 0
    rd = subprocess.run([DRAT, cnf, proof, '-t', str(tlimit)], capture_output=True, text=True)
    ver = 's VERIFIED' in rd.stdout
    return ks, ver, t1 - t0, time.time() - t1

def sha(path):
    h = hashlib.sha256(); h.update(open(path, 'rb').read()); return h.hexdigest()

def build(Xpath, rstr, M, tlev, out, core):
    import numpy as np
    X = np.load(Xpath); N = len(X); r = F(rstr); Rf = float(r) ** 0.5
    CT = X[:M, :M - 1]                                     # float contacts (regular simplex in coordinates 0..M-2)
    s2f = 2 * float(r) * M / (M - 1)
    assert np.allclose(X[:M, M - 1:], 0) and np.allclose((CT * CT).sum(1), float(r), atol=1e-12) and np.allclose(CT.sum(0), 0, atol=1e-12)
    assert all(abs(((CT[i] - CT[j]) ** 2).sum() - s2f) < 1e-12 for i in range(M) for j in range(i + 1, M)), 'contacts not regular'
    A = CT[:M - 1].T                                       # columns p_1..p_{M-1}
    LAM = 1 - 1e-9
    pts = []
    for i in range(M):                                     # exact contacts: p_i = e_i (i < M-1), p_M = -sum
        a = [Q if k == i else 0 for k in range(M - 1)] if i < M - 1 else [-Q] * (M - 1)
        pts.append((a, [0] * (DIM - M + 1)))
    for i in range(M, N):
        x = LAM * X[i]; al = np.linalg.solve(A, x[:M - 1])
        pts.append(([int(round(v * Q)) for v in al], [int(round(v * Q)) for v in x[M - 1:]]))
    Gn, Gd, scale, D2, ok, msgs, unit = exact_checks(pts, r, M)
    print('exact admissibility:', ok, msgs[:5], 'unit pairs:', unit); sys.stdout.flush()
    if not ok: raise SystemExit('not admissible')
    thr = F(tlev) ** 2 - F(1, 10 ** 8)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if F(D2[i][j], scale) >= thr]
    T2 = min(F(D2[i][j], scale) for i, j in edges)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if F(D2[i][j], scale) >= T2]
    print('N = %d, far edges %d, T2 = %s ~ %.9f, T ~ %.9f' % (N, len(edges), T2, float(T2), float(T2) ** 0.5)); sys.stdout.flush()
    verts = list(range(N))
    if core:
        from pysat.solvers import Cadical153
        import random
        random.seed(1)
        var = lambda v, c: v * K + c + 1; sel = lambda v: N * K + v + 1
        S = Cadical153()
        for v in range(N):
            if v < M: S.add_clause([var(v, v)])
            else: S.add_clause([-sel(v)] + [var(v, c) for c in range(K)])
        for (u, v) in edges:
            for c in range(K): S.add_clause([-var(u, c), -var(v, c)])
        assum = [sel(v) for v in range(M, N)]
        assert S.solve(assumptions=assum) is False, 'not UNSAT'
        cur = sorted(set(S.get_core()))
        for it in range(3):
            random.shuffle(cur)
            if S.solve(assumptions=cur) is False:
                c2 = sorted(set(S.get_core()))
                if len(c2) < len(cur): cur = c2
        print('core after core-extraction:', len(cur)); sys.stdout.flush()
        i = 0
        cur = sorted(cur)
        while i < len(cur):
            trial = cur[:i] + cur[i + 1:]
            S.conf_budget(200000); res = S.solve_limited(assumptions=trial)
            if res is False:
                c2 = sorted(set(S.get_core())); cur = [x for x in trial if x in set(c2)] if c2 else trial
            else: i += 1
        S.delete()
        verts = list(range(M)) + sorted(l - N * K - 1 for l in cur)
        print('minimal-ish core: %d vertices (incl. %d contacts)' % (len(verts), M)); sys.stdout.flush()
    sub = set(verts); sedges = [(u, v) for (u, v) in edges if u in sub and v in sub]
    base = out[:-5] if out.endswith('.json') else out
    cnf = base + '.cnf'; proof = base + '.drat'
    ncl = write_cnf(cnf, verts, M, sedges)
    ks, ver, tk, td = drat_check(cnf, proof)
    print('kissat %s (%.1fs), drat-trim VERIFIED=%s (%.1fs), clauses %d' % (ks, tk, ver, td, ncl))
    rec = {'what': 'snap7 cert8: t(J) >= sqrt(T2) for exact finite J in R^7 (8 colours)', 'r': str(r), 'M': M, 'Q': Q,
           'basis': 'contacts p_1..p_{M-1} (Gram r on diagonal, r - s2/2 off), then orthonormal e', 's2': str(gram(r, M)[1]),
           'points_a': [p[0] for p in pts], 'points_g': [p[1] for p in pts], 'T2': str(T2), 'T_float': float(T2) ** 0.5,
           'core': verts, 'core_size': len(verts), 'core_edges': len(sedges), 'cnf_sha256': sha(cnf), 'kissat': ks,
           'drat_verified': ver, 'seconds': [round(tk, 1), round(td, 1)], 'source': Xpath, 't_level': tlev}
    json.dump(rec, open(out, 'w'))
    print('wrote', out)

def check(path):
    d = json.load(open(path)); r = F(d['r']); M = d['M']; assert d['Q'] == Q
    pts = list(zip(d['points_a'], d['points_g'])); core = d['core']
    sub = [pts[v] for v in core]
    Gn, Gd, scale, D2, ok, msgs, unit = exact_checks(sub, r, M)       # admissibility of the core set itself
    print('core set admissible (diam 1, smallest ball B(0, sqrt r), M contacts):', ok, msgs[:3], 'unit pairs', unit)
    T2 = F(d['T2']); n = len(sub)
    edges = [(core[i], core[j]) for i in range(n) for j in range(i + 1, n) if F(D2[i][j], scale) >= T2]
    base = path[:-5]; cnf = base + '.chk.cnf'; proof = base + '.chk.drat'
    write_cnf(cnf, core, M, edges)
    same = sha(cnf) == d['cnf_sha256']
    ks, ver, tk, td = drat_check(cnf, proof)
    print('T2 = %s (T ~ %.9f), core %d vertices, %d far edges, cnf identical to build: %s' % (T2, float(T2) ** 0.5, n, len(edges), same))
    print('kissat %s, drat-trim VERIFIED = %s  (%.1fs + %.1fs)' % (ks, ver, tk, td))
    os.remove(proof)
    return ok and ver

if __name__ == '__main__':
    if sys.argv[1] == 'build': build(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6], '--core' in sys.argv)
    else: sys.exit(0 if check(sys.argv[2]) else 1)
