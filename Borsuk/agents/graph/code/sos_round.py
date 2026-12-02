#!/usr/bin/env python3
"""Exact rounding and verification of the level-2 Lasserre dual certificate (p17_dual.py) for H = Cay(Z_N, ±S) in R^d.
Rounds every dual block to an exactly PSD rational matrix (Gram form sum_k mu_k v_k v_k^T with integer v_k, rational mu_k > 0),
lam to nonnegative rationals, recomputes R = C^T K C + sym(C^T k e0^T) + c0 E00 exactly (C = exact facial reduction from the
graph), and checks Z_W = -R - kappa E00 >= 0 by exact LDL^T.  Writes a JSON certificate (integers) if the check succeeds.
Usage: sos_round.py GRAPHSPEC d IN.npz IN_C.json KAPPA_FRACTION OUT.json [VDEN] [MUDEN]"""
import sys, json, time, numpy as np
from fractions import Fraction as F
t0 = time.time()
from graphspec import parse
SPEC, d = sys.argv[1], int(sys.argv[2])
IN, INC, KF, OUT = sys.argv[3], sys.argv[4], float(sys.argv[5]), sys.argv[6]
VDEN = int(sys.argv[7]) if len(sys.argv) > 7 else 10 ** 7
MUDEN = int(sys.argv[8]) if len(sys.argv) > 8 else 10 ** 9
N, EDGES = parse(SPEC); EDGESET = set(EDGES)
adj = lambda a, b: a != b and (min(a, b), max(a, b)) in EDGESET
n = N - 1
P = [(i, j) for i in range(1, N) for j in range(i, N)]; pid = {p: k for k, p in enumerate(P)}; m = len(P)
gp = lambda i, j: pid[(min(i, j), max(i, j))]
def Dvec(i, j):
    v = {}
    if i == 0: v[gp(j, j)] = 1
    else:
        v[gp(i, i)] = v.get(gp(i, i), 0) + 1; v[gp(j, j)] = v.get(gp(j, j), 0) + 1; v[gp(i, j)] = v.get(gp(i, j), 0) - 2
    return v
NE = [Dvec(i, j) for i in range(N) for j in range(i + 1, N) if not adj(i, j)]
Cj = json.load(open(INC)); g0 = [F(x) for x in Cj['g0']]; Bc = [[F(x) for x in col] for col in Cj['B']]; r = len(Bc)
C = [[g0[p]] + [Bc[k][p] for k in range(r)] for p in range(m)]
D = np.load(IN, allow_pickle=True)
def psd_round(Z):
    Z = (np.asarray(Z, float) + np.asarray(Z, float).T) / 2
    w, V = np.linalg.eigh(Z); tol = 1e-13 * max(1.0, abs(w).max())
    terms = []
    for k in range(len(w)):
        if w[k] > tol:
            mu = F(int(round(w[k] * MUDEN)), MUDEN)
            if mu <= 0: continue
            v = [int(round(x * VDEN)) for x in V[:, k]]
            terms.append((mu, v))
    return terms                                    # Z_exact = sum mu * v v^T / VDEN^2
def exact_mat(terms, size):
    M = [[F(0)] * size for _ in range(size)]
    for mu, v in terms:
        c = mu / (VDEN * VDEN)
        for a in range(size):
            if v[a] == 0: continue
            ca = c * v[a]
            row = M[a]
            for b in range(size):
                if v[b]: row[b] += ca * v[b]
    return M
TY = psd_round(D['ZY']); TS = psd_round(D['ZS']); TA = psd_round(D['ZA'])
Tf = [psd_round(Z) for Z in D['Zf']]
lam_raw = D['lam']
lam = [F(max(0, int(round(float(x) * MUDEN))), MUDEN) for x in np.atleast_1d(lam_raw) if x is not None][:len(NE)] if lam_raw is not None and lam_raw.dtype != object else []
lam = lam + [F(0)] * (len(NE) - len(lam))
print(json.dumps({'rounded_sec': round(time.time() - t0, 1), 'ranks': [len(TY), len(TS), len(TA)]}), flush=True)
ZY = exact_mat(TY, n)
sym = [(i, j) for i in range(1, N) for j in range(i, N)]; ns = len(sym)
alt = [(i, j) for i in range(1, N) for j in range(i + 1, N)]; na = len(alt)
ZS = exact_mat(TS, ns); ZA = exact_mat(TA, na); Zf = [exact_mat(T, n) for T in Tf]
print(json.dumps({'exact_blocks_sec': round(time.time() - t0, 1)}), flush=True)
K = {}; k = [F(0)] * m; c0 = F(0)
def addK(p, q, val):
    if val: K[(p, q)] = K.get((p, q), F(0)) + val
for a, (i, j) in enumerate(sym):
    row = ZS[a]
    for b, (k_, l) in enumerate(sym):
        z = row[b]
        if not z: continue
        addK(gp(i, k_), gp(j, l), z / 2); addK(gp(i, l), gp(j, k_), z / 2); addK(gp(i, j), gp(k_, l), -z / d)
for a, (i, j) in enumerate(alt):
    row = ZA[a]
    for b, (k_, l) in enumerate(alt):
        z = row[b]
        if not z: continue
        addK(gp(i, k_), gp(j, l), z / 2); addK(gp(i, l), gp(j, k_), -z / 2)
for i in range(1, N):
    for j in range(1, N):
        k[gp(i, j)] += ZY[i - 1][j - 1]
for t, v in enumerate(NE):
    Z = Zf[t]
    for i in range(1, N):
        for j in range(1, N):
            z = Z[i - 1][j - 1]
            if not z: continue
            k[gp(i, j)] += z
            for p, c in v.items(): addK(p, gp(i, j), -c * z)
    for p, c in v.items(): k[p] -= c * lam[t]
    c0 += lam[t]
print(json.dumps({'K_sec': round(time.time() - t0, 1), 'K_nnz': len(K)}), flush=True)
# R = C^T Ksym C + sym(C^T k e0^T) + c0 E00 ;  Ksym = (K + K^T)/2
R = [[F(0)] * (r + 1) for _ in range(r + 1)]
# accumulate via K entries: (C^T K C)_{ab} = sum_{p,q} K_pq C_pa C_qb ; use symmetrised contribution
CT = [[C[p][a] for p in range(m)] for a in range(r + 1)]
KC = [[F(0)] * (r + 1) for _ in range(m)]         # (Ksym C)_{p,b}
for (p, q), val in K.items():
    h = val / 2
    Cq = C[q]; Cp = C[p]
    rowp = KC[p]; rowq = KC[q]
    for b in range(r + 1):
        if Cq[b]: rowp[b] += h * Cq[b]
        if Cp[b]: rowq[b] += h * Cp[b]
for a in range(r + 1):
    Ra = R[a]
    for p in range(m):
        cpa = C[p][a]
        if not cpa: continue
        rowp = KC[p]
        for b in range(r + 1):
            if rowp[b]: Ra[b] += cpa * rowp[b]
Ck = [sum((C[p][a] * k[p] for p in range(m) if k[p] and C[p][a]), F(0)) for a in range(r + 1)]
for a in range(r + 1):
    R[a][0] += Ck[a] / 2; R[0][a] += Ck[a] / 2
R[0][0] += c0
print(json.dumps({'R_sec': round(time.time() - t0, 1)}), flush=True)
def ldl_psd(M):
    A = [row[:] for row in M]; sz = len(A)
    for c in range(sz):
        piv = A[c][c]
        if piv < 0: return False, c, piv
        if piv == 0:
            if any(A[c][j] != 0 for j in range(c + 1, sz)): return False, c, 'zero pivot with nonzero row'
            continue
        for i in range(c + 1, sz):
            if A[i][c] == 0: continue
            f = A[i][c] / piv
            Ai = A[i]; Ac = A[c]
            for j in range(c + 1, sz):
                if Ac[j]: Ai[j] -= f * Ac[j]
    return True, None, None
kap = F(KF).limit_denominator(10 ** 6)
ZW = [[-x for x in row] for row in R]; ZW[0][0] -= kap
ok, where, val = ldl_psd(ZW)
res = {'kappa': str(kap), 'ZW_psd': ok, 'fail_at': where, 'fail_val': str(val), 'sec': round(time.time() - t0, 1)}
print(json.dumps(res), flush=True)
if ok:
    cert = {'graph': {'nv': N, 'edges': EDGES, 'd': d, 'spec': SPEC}, 'VDEN': VDEN, 'kappa': str(kap),
            'ZY': [[str(mu), v] for mu, v in TY], 'ZS': [[str(mu), v] for mu, v in TS], 'ZA': [[str(mu), v] for mu, v in TA],
            'Zf': [[[str(mu), v] for mu, v in T] for T in Tf], 'lam': [str(x) for x in lam], 'C': Cj}
    json.dump(cert, open(OUT, 'w'))
