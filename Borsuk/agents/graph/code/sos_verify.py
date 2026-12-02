#!/usr/bin/env python3
"""Independent exact verifier of a level-2 certificate (format of sos_round.py / p17_round.py) that a graph H is not a diameter
subgraph in R^d (no map V -> R^d with |x_a - x_b| = 1 on edges and <= 1 on non-edges; coincidences allowed).
Recomputes from the certificate data alone (not using p17_round's R):
  Phi(G) = <ZY, G> + sum_{(mu,v) in ZS} mu [tr(TGTG) - tr(TG)^2/d] + sum_{(mu,v) in ZA} mu [-tr(AGAG)]
           + sum_f [ lam_f (1 - D_f(G)) + (1 - D_f(G)) <Zf, G> ],
  T = sum_a v_a (e_i e_j^T + e_j e_i^T)/2 / VDEN (a = (i<=j)),  A = sum_a v_a (e_i e_j^T - e_j e_i^T)/2 / VDEN (a = (i<j)),
with G = Gram matrix of x_1..x_{N-1} (x_0 = 0).  For every realisation each summand is >= 0:
  tr(TGTG) - tr(TG)^2/d = |X^T T X|_F^2 - <X^T T X, I_d>^2/d >= 0 (Cauchy-Schwarz in Sym(R^d)), -tr(AGAG) = |X^T A X|_F^2,
  <Z, G> >= 0 for Z, G >= 0, lam_f, 1 - D_f >= 0.
Checks: (1) C = (g0 | B) parametrises exactly the solutions of the edge equations (D = 1 on edges; rank B = dim null);
(2) every mu > 0, lam >= 0; (3) Phi(G(phi)) = phi~^T M phi~ (phi~ = (1, phi)) with M computed here; (4) -M - kappa E00 is PSD
(exact LDL^T), kappa > 0.  Then Phi < 0 on every solution of the edge equations: contradiction.  Also self-tests the trace
formulas against the index formulas on random integer data.  Usage: sos_verify.py CERT.json   (graph from cert['graph']: 'edges' + 'nv', or circulant 'N' + 'S')"""
import sys, json, random, time, math
import numpy as np
from fractions import Fraction as F
t0 = time.time()
cert = json.load(open(sys.argv[1]))
gr = cert['graph']; d = gr['d']
VD = int(cert['VDEN']); kap = F(cert['kappa'])
if 'edges' in gr:
    N = gr['nv']; EDGESET = {(min(a, b), max(a, b)) for a, b in gr['edges']}
    adj = lambda a, b: a != b and (min(a, b), max(a, b)) in EDGESET
else:
    N, S = gr['N'], gr['S']; SS = {s % N for s in S} | {(-s) % N for s in S}
    adj = lambda a, b: a != b and ((b - a) % N) in SS
n = N - 1
pairs = [(i, j) for i in range(1, N) for j in range(i, N)]; key = {p: t for t, p in enumerate(pairs)}; m = len(pairs)
kk = lambda i, j: key[(i, j) if i <= j else (j, i)]
g0 = [F(x) for x in cert['C']['g0']]; Bc = [[F(x) for x in col] for col in cert['C']['B']]; r = len(Bc)
Gaff = [[g0[p]] + [Bc[t][p] for t in range(r)] for p in range(m)]           # G_p = Gaff[p] . phi~
def Daff(a, b):
    if a == 0: return Gaff[kk(b, b)][:]
    if b == 0: return Gaff[kk(a, a)][:]
    return [Gaff[kk(a, a)][t] + Gaff[kk(b, b)][t] - 2 * Gaff[kk(a, b)][t] for t in range(r + 1)]
def rank(rows):
    A = [row[:] for row in rows]; rk = 0; cols = len(A[0]) if A else 0
    for c in range(cols):
        piv = next((i for i in range(rk, len(A)) if A[i][c] != 0), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        for i in range(len(A)):
            if i != rk and A[i][c] != 0:
                f = A[i][c] / A[rk][c]; A[i] = [x - f * y for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk
# (1) parametrisation
edge_rows = []; NE = []
for a in range(N):
    for b in range(a + 1, N):
        Dv = Daff(a, b)
        if adj(a, b):
            assert Dv[0] == 1 and all(x == 0 for x in Dv[1:]), ('edge equation fails', a, b)
            row = [F(0)] * m
            if a == 0: row[kk(b, b)] += 1
            else: row[kk(a, a)] += 1; row[kk(b, b)] += 1; row[kk(a, b)] -= 2
            edge_rows.append(row)
        else: NE.append((a, b, Dv))
rkA = rank(edge_rows); rkB = rank([[Bc[t][p] for p in range(m)] for t in range(r)])
assert rkB == r and r == m - rkA, ('parametrisation not complete', rkA, rkB, r, m)
print(json.dumps({'check1_param': 'ok', 'rankA': rkA, 'r': r, 'sec': round(time.time() - t0, 1)}), flush=True)
# (2) signs
terms = {k: [(F(mu), [int(x) for x in v]) for mu, v in cert[k]] for k in ('ZY', 'ZS', 'ZA')}
Tf = [[(F(mu), [int(x) for x in v]) for mu, v in T] for T in cert['Zf']]
lam = [F(x) for x in cert['lam']]
assert len(Tf) == len(NE) and len(lam) == len(NE)
assert all(mu > 0 for k in terms for mu, v in terms[k]) and all(mu > 0 for T in Tf for mu, v in T) and all(l >= 0 for l in lam) and kap > 0
print(json.dumps({'check2_signs': 'ok', 'nonedges': len(NE), 'lam_pos': sum(1 for l in lam if l > 0), 'terms': {k: len(terms[k]) for k in terms}, 'Zf_terms': sum(len(T) for T in Tf)}), flush=True)
# integer basis matrices: G_t = Gint[t] / L
L = 1
for row in Gaff:
    for x in row: L = L * x.denominator // math.gcd(L, x.denominator)
Gint = []
for t in range(r + 1):
    M_ = np.zeros((n, n), dtype=object)
    for (i, j), p in key.items():
        val = int(Gaff[p][t] * L); M_[i - 1, j - 1] = val; M_[j - 1, i - 1] = val
    Gint.append(M_)
GV = np.array([Gint[t].reshape(-1) for t in range(r + 1)], dtype=object)          # (r+1) x n^2
def lin_from_Z(tlist):                                    # <Z, G_t> * VD^2 * L as Fractions, Z = sum mu v v^T / VD^2
    out = [F(0)] * (r + 1)
    for mu, v in tlist:
        vv = np.array(v, dtype=object); P = np.outer(vv, vv).reshape(-1)
        vals = GV.dot(P)
        out = [o + mu * int(x) for o, x in zip(out, vals)]
    return [o / (VD * VD * L) for o in out]
Mq = [[F(0)] * (r + 1) for _ in range(r + 1)]
def add_sym_outer(u, w, c):                               # Mq += c (u w^T + w u^T)/2
    for s in range(r + 1):
        if u[s] == 0 and w[s] == 0: continue
        for t in range(r + 1):
            val = u[s] * w[t] + w[s] * u[t]
            if val: Mq[s][t] += c * val / 2
e0 = [F(1)] + [F(0)] * r
# ZY
zy = lin_from_Z(terms['ZY']); add_sym_outer(e0, zy, F(1))
# ZS: tr(T G_s T G_t) - tr(T G_s) tr(T G_t)/d with T2 = 2*VD*T integer
symrows = [(i, j) for i in range(1, N) for j in range(i, N)]; altrows = [(i, j) for i in range(1, N) for j in range(i + 1, N)]
def quad_terms(tlist, rows, kind):
    acc = np.zeros((r + 1, r + 1), dtype=object); acc[:, :] = F(0)
    for mu, v in tlist:
        T2 = np.zeros((n, n), dtype=object); T2[:, :] = 0
        for a, (i, j) in enumerate(rows):
            if kind == 'S':
                if i == j: T2[i - 1, i - 1] += 2 * v[a]
                else: T2[i - 1, j - 1] += v[a]; T2[j - 1, i - 1] += v[a]
            else:
                T2[i - 1, j - 1] += v[a]; T2[j - 1, i - 1] -= v[a]
        H = [T2.dot(Gint[t]) for t in range(r + 1)]
        HV = np.array([h.reshape(-1) for h in H], dtype=object)                # vec(H_s)
        HT = np.array([h.T.reshape(-1) for h in H], dtype=object)              # vec(H_t^T)
        TR = HV.dot(HT.T)                                                     # tr(H_s H_t)
        if kind == 'S':
            tr1 = np.array([sum(H[t][i, i] for i in range(n)) for t in range(r + 1)], dtype=object)
            Q = d * TR - np.outer(tr1, tr1)                                   # d * 4 VD^2 L^2 * [..]
            acc = acc + Q * mu
        else:
            acc = acc - TR * mu                                               # -tr(AGAG) * 4 VD^2 L^2
    den = (4 * VD * VD * L * L * (d if kind == 'S' else 1))
    return [[F(acc[s, t]) / den for t in range(r + 1)] for s in range(r + 1)]
for kind, rows in (('S', symrows), ('A', altrows)):
    Q = quad_terms(terms['Z' + kind], rows, kind)
    for s in range(r + 1):
        for t in range(r + 1): Mq[s][t] += Q[s][t]
    print(json.dumps({'block': kind, 'sec': round(time.time() - t0, 1)}), flush=True)
# non-edges
for (a, b, Dv), T, lf in zip(NE, Tf, lam):
    zf = lin_from_Z(T)
    add_sym_outer(e0, zf, F(1)); add_sym_outer(Dv, zf, F(-1))
    Mq[0][0] += lf; add_sym_outer(e0, Dv, -lf)
print(json.dumps({'nonedges_sec': round(time.time() - t0, 1)}), flush=True)
# (4) -M - kappa E00 PSD
A = [[-x for x in row] for row in Mq]; A[0][0] -= kap
def ldl_psd(A):
    sz = len(A)
    for c in range(sz):
        piv = A[c][c]
        if piv < 0: return False, c
        if piv == 0:
            if any(A[c][j] != 0 for j in range(c + 1, sz)): return False, c
            continue
        for i in range(c + 1, sz):
            if A[i][c] == 0: continue
            f = A[i][c] / piv
            for j in range(c + 1, sz):
                if A[c][j]: A[i][j] -= f * A[c][j]
    return True, None
ok, where = ldl_psd(A)
# self-test of trace formulas vs index formulas (random small integers)
random.seed(1); nn = 5
def selftest():
    G = [[0] * nn for _ in range(nn)]
    X = [[random.randint(-3, 3) for _ in range(d)] for _ in range(nn)]
    G = [[sum(X[i][k] * X[j][k] for k in range(d)) for j in range(nn)] for i in range(nn)]
    rowsS = [(i, j) for i in range(nn) for j in range(i, nn)]; rowsA = [(i, j) for i in range(nn) for j in range(i + 1, nn)]
    vS = [random.randint(-5, 5) for _ in rowsS]; vA = [random.randint(-5, 5) for _ in rowsA]
    idxS = sum(vS[a] * vS[b] * (F(G[i][k] * G[j][l] + G[i][l] * G[j][k], 2) - F(G[i][j] * G[k][l], d)) for a, (i, j) in enumerate(rowsS) for b, (k, l) in enumerate(rowsS))
    idxA = sum(vA[a] * vA[b] * F(G[i][k] * G[j][l] - G[i][l] * G[j][k], 2) for a, (i, j) in enumerate(rowsA) for b, (k, l) in enumerate(rowsA))
    T = [[F(0)] * nn for _ in range(nn)]; Aa = [[F(0)] * nn for _ in range(nn)]
    for a, (i, j) in enumerate(rowsS):
        if i == j: T[i][i] += vS[a]
        else: T[i][j] += F(vS[a], 2); T[j][i] += F(vS[a], 2)
    for a, (i, j) in enumerate(rowsA): Aa[i][j] += F(vA[a], 2); Aa[j][i] -= F(vA[a], 2)
    mm = lambda P, Q: [[sum(P[i][k] * Q[k][j] for k in range(nn)) for j in range(nn)] for i in range(nn)]
    tr = lambda P: sum(P[i][i] for i in range(nn))
    TG = mm(T, G); AG = mm(Aa, G)
    trS = tr(mm(TG, TG)) - tr(TG) ** 2 / d; trA = -tr(mm(AG, AG))
    # direct tensor computation from X: |X^T T X|^2 - tr^2/d >= 0 and |X^T A X|^2
    XT = [[X[i][k] for i in range(nn)] for k in range(d)]
    def sand(P):  # X^T P X (d x d)
        PX = [[sum(P[i][j] * X[j][k] for j in range(nn)) for k in range(d)] for i in range(nn)]
        return [[sum(XT[a][i] * PX[i][b] for i in range(nn)) for b in range(d)] for a in range(d)]
    M1 = sand(T); M2 = sand(Aa)
    dirS = sum(M1[a][b] ** 2 for a in range(d) for b in range(d)) - sum(M1[a][a] for a in range(d)) ** 2 / d
    dirA = sum(M2[a][b] ** 2 for a in range(d) for b in range(d))
    return idxS == trS == dirS and idxA == trA == dirA and dirS >= 0
st = all(selftest() for _ in range(5))
print(json.dumps({'check3_selftest_trace_formulas': st, 'check4_minusM_minus_kappa_PSD': ok, 'fail_at': where, 'kappa': str(kap),
                  'VERDICT': 'CERTIFIED: no realisation' if (ok and st) else 'NOT CERTIFIED', 'sec': round(time.time() - t0, 1)}), flush=True)
