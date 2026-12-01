#!/usr/bin/env python3
"""SDP lower bounds for diameter-graph realisations (exact by weak duality; numerical here):
r_SDP(H) = min t s.t. Gram M >= 0, M_xx <= t, M_xx + M_yy - 2 M_xy = 1 on E(H), <= 1 on non-edges.
Every finite X (any dimension) of diameter 1 with a homomorphism H -> G(X) has squared circumradius r(X) >= r_SDP(H);
in R^4 Jung gives r(X) <= 2/5, so r_SDP(H) > 2/5 excludes H from R^4 altogether, r_SDP(H) > 0.384 from the band.
chi_v(H) = 1 - 1/lambda, lambda = min max_E <v_x, v_y> over unit vectors (vector chromatic number, Karger-Motwani-Sudan);
B6: r(X) >= (1 - 1/chi_v(H))/2.
Usage: rsdp.py GRAPH [GRAPH ...]   (specs of qstar.py / gf2.py)"""
import sys, json, numpy as np, cvxpy as cp
sys.path.insert(0, 'Borsuk/agents/cex4')
from gfam import build as load
def r_sdp(N, E):
    Es = set(E); M = cp.Variable((N, N), PSD=True); t = cp.Variable()
    cons = [cp.diag(M) <= t]
    for i in range(N):
        for j in range(i + 1, N):
            d = M[i, i] + M[j, j] - 2 * M[i, j]
            cons.append(d == 1 if (i, j) in Es else d <= 1)
    p = cp.Problem(cp.Minimize(t), cons); p.solve(solver='CLARABEL')
    return float(t.value), p.status
def chi_v(N, E):
    M = cp.Variable((N, N), PSD=True); lam = cp.Variable()
    cons = [cp.diag(M) == 1] + [M[i, j] <= lam for (i, j) in E]
    p = cp.Problem(cp.Minimize(lam), cons); p.solve(solver='CLARABEL')
    l = float(lam.value); return (1 - 1 / l) if l < 0 else float('inf'), p.status
def chi_le(N, E, K):
    from pysat.solvers import Cadical153
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N): s.add_clause([v(i, c) for c in range(K)])
    for (i, j) in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    r = s.solve(); s.delete(); return r
NOR = '--nor' in sys.argv
for spec in [a for a in sys.argv[1:] if not a.startswith('--')]:
    N, E = load(spec); E = sorted(set(tuple(sorted(e)) for e in E))
    chi = next(k for k in range(1, 15) if chi_le(N, E, k))
    cv, st2 = chi_v(N, E)
    if NOR or N > 70: rs, st1 = float('nan'), 'skipped'
    else: rs, st1 = r_sdp(N, E)
    print(json.dumps({'graph': spec, 'N': N, 'E': len(E), 'chi': chi, 'r_sdp': round(rs, 6), 'chi_v': round(cv, 5), 'r_from_chi_v': round((1 - 1 / cv) / 2, 6), 'status': [st1, st2]})); sys.stdout.flush()
