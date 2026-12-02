#!/usr/bin/env python3
"""Graph-first screening of circulant counting candidates (node D7/D11, counting mechanism).
G = Cay(Z_N, ±S). Candidate for a Borsuk counterexample in R^d iff (necessary conditions, notes/B_graph_caps.md):
  omega(G) <= d-1 (vertex-transitive diameter graphs on N >= d^2/(d-2) vertices are K_d-free),
  alpha(G) <= a with N > a(d+1)  (so chi >= chi_f >= N/a > d+1),
  chi_v(G) <= d+1 (Lemma V; for circulants an LP over cosine spectra, exact by symmetrisation).
Survivors are written to OUT (jsonl) for the realisability test (circ_realize.py).
Usage: circ_screen.py d a NMIN NMAX OUT"""
import sys, json, itertools, numpy as np
from scipy.optimize import linprog
d, a, NMIN, NMAX, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
def cliques_upto(N, adjmask, limit):
    """max clique size, stopping early once > limit (returns limit+1)."""
    best = 0
    def bk(R, P):
        nonlocal best
        if R > best: best = R
        if best > limit: return
        while P:
            if R + bin(P).count('1') <= best: return
            v = (P & -P).bit_length() - 1; P &= P - 1
            bk(R + 1, P & adjmask[v])
            if best > limit: return
    bk(0, (1 << N) - 1)
    return best
def chi_v(N, S):
    ks = list(range(0, N // 2 + 1)); m = len(ks)
    # variables: uhat_k >= 0 (k in ks), z. u(s) = (1/N) sum_k mult_k uhat_k cos(2 pi k s / N), mult = 1 for k=0 or k=N/2 else 2
    mult = np.array([1 if (k == 0 or 2 * k == N) else 2 for k in ks], float)
    A_ub = []; b_ub = []
    for s in S:
        row = list(mult * np.cos(2 * np.pi * np.array(ks) * s / N) / N) + [-1.0]; A_ub.append(row); b_ub.append(0.0)
    A_eq = [list(mult / N) + [0.0]]; b_eq = [1.0]          # u(0) = 1
    c = [0.0] * m + [1.0]
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * m + [(None, None)], method='highs')
    z = r.x[-1]
    return float('inf') if z >= 0 else 1 - 1 / z
out = open(OUT, 'a'); cnt = 0; kept = 0
for N in range(NMIN, NMAX + 1):
    if N <= a * (d + 1): continue
    H = N // 2
    for r_ in range(1, H + 1):
        for S in itertools.combinations(range(1, H + 1), r_):
            if np.gcd.reduce([N] + list(S)) > 1: continue      # skip exactly the disconnected circulants (2026-12-02 fix: earlier versions also skipped connected ones without a unit generator)
            cnt += 1
            Sfull = set(S) | {N - s for s in S}
            adj = [sum(1 << ((i + s) % N) for s in Sfull) for i in range(N)]
            cadj = [((1 << N) - 1) & ~adj[i] & ~(1 << i) for i in range(N)]
            if cliques_upto(N, adj, d - 1) > d - 1: continue
            if cliques_upto(N, cadj, a) > a: continue
            cv = chi_v(N, S)
            rec = {'N': N, 'S': list(S), 'deg': len(Sfull), 'chi_v': round(cv, 4), 'ok_v': bool(cv <= d + 1 + 1e-9)}
            out.write(json.dumps(rec) + '\n'); kept += 1
    out.flush()
print(json.dumps({'d': d, 'a': a, 'N': [NMIN, NMAX], 'tested': cnt, 'kept(omega,alpha)': kept}))
