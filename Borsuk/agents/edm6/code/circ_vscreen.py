#!/usr/bin/env python3
"""edm6 E2 screen: for each circulant Cay(Z_N, +-S) from circ_enum (omega <= 5, alpha <= 4), compute
 - chi_v = strict vector chromatic number = theta(complement) via the circulant LP (graph agent's circ_screen.chi_v),
 - exact alpha (<= 4 by construction; alpha < 4 flagged), 
and keep chi_v <= 7 (Lemma V+: a diameter graph in R^6 has theta(Gbar) <= 1/(1-2r) <= 7).
Usage: circ_vscreen.py OUT.jsonl FILE...   (FILE lines: N s1 s2 ...)"""
import sys, json, numpy as np
from scipy.optimize import linprog
def chi_v(N, S):
    ks = list(range(0, N // 2 + 1)); m = len(ks)
    mult = np.array([1 if (k == 0 or 2 * k == N) else 2 for k in ks], float)
    A_ub = []; b_ub = []
    for s in S:
        A_ub.append(list(mult * np.cos(2 * np.pi * np.array(ks) * s / N) / N) + [-1.0]); b_ub.append(0.0)
    A_eq = [list(mult / N) + [0.0]]; b_eq = [1.0]
    c = [0.0] * m + [1.0]
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * m + [(None, None)], method='highs')
    z = r.x[-1]
    return float('inf') if z >= 0 else 1 - 1 / z
def alpha(N, S):
    SS = set(S) | {N - s for s in S}
    nadj = [[(j - i) % N not in SS and i != j for j in range(N)] for i in range(N)]
    best = 0
    def bk(R, P):
        nonlocal best
        if R > best: best = R
        for idx, v in enumerate(P):
            if R + len(P) - idx <= best: return
            bk(R + 1, [w for w in P[idx + 1:] if nadj[v][w]])
    bk(1, [w for w in range(1, N) if nadj[0][w]])
    return best
out = open(sys.argv[1], 'w'); tot = 0; kept = 0
for fn in sys.argv[2:]:
    for line in open(fn):
        t = [int(x) for x in line.split()]
        if not t: continue
        N, S = t[0], t[1:]; tot += 1
        cv = chi_v(N, S)
        if cv <= 7 + 1e-7:
            a = alpha(N, S); kept += 1
            out.write(json.dumps({'N': N, 'S': S, 'deg': len(set(S) | {N - s for s in S}), 'chi_v': round(cv, 6), 'alpha': a, 'count_bound': -(-N // a)}) + '\n')
out.close()
print(json.dumps({'tested': tot, 'kept_chi_v<=7': kept}))
