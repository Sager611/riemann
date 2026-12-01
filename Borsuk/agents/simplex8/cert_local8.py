#!/usr/bin/env python3
"""simplex8 — exact local certificate for Lemma Phi (n = 8) in the box |d|_inf <= rho around p* = (1/4,1/4,1/4,1/4).
d = (a, b, a2, b2): t = 1/4 + a, delta = 1/4 + b, t' = 1/4 + a2, delta' = 1/4 + b2.
In the box: Nw <= N^L := min(L1, 4t, 4 delta), L1 = 1 - (2/3) a - 2 b (tangent plane of the concave N1 at p*),
and N_I = min(4t, 4 delta) when rho < 1/28.  Phi_8 <= Phi_loc = min over 36 quadratic pieces
P_k = 18 (x + y) - R,  x in {t' N^L_opt, delta N'^L_opt},  y in {t N'^L_opt, delta' N^L_opt}.
P_k = l_k(d) + q_k(d) (no constant term).  For each face F_{m,s} = {d_m = s, |d_j| <= 1} of the unit cube an exact
rational theta (probability vector) gives max_{e in F} sum_k theta_k l_k(e) <= -c_face.  Then for |d|_inf = r <= rho:
Phi_loc(d) <= -c r + C r^2,  C = max_k sum |coeff(q_k)|.  Checks -c + C rho < 0 exactly."""
import itertools, json, sys
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
rho = Fr(1, 32)
# polynomials: dict {(e_a, e_b, e_a2, e_b2): Fr}
def P(d): return {k: Fr(v) for k, v in d.items() if v != 0}
def add(p, q, s=1):
    r = dict(p)
    for k, v in q.items(): r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v != 0}
def mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(x + y for x, y in zip(k1, k2)); r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}
def sc(p, s): return {k: s * v for k, v in p.items() if s * v != 0}
Z = (0, 0, 0, 0)
def var(i): e = [0, 0, 0, 0]; e[i] = 1; return P({tuple(e): 1})
one = P({Z: 1}); q4 = sc(one, Fr(1, 4))
t, dl, t2, dl2 = add(q4, var(0)), add(q4, var(1)), add(q4, var(2)), add(q4, var(3))
def Nopts(tt, dd, ia, ib):
    L1 = add(add(one, sc(var(ia), Fr(-2, 3))), sc(var(ib), -2))
    return [L1, sc(tt, 4), sc(dd, 4)]
N1o, N2o = Nopts(t, dl, 0, 1), Nopts(t2, dl2, 2, 3)
R = add(add(add(sc(mul(t, t2), 16), sc(add(t, t2), 2)), sc(add(dl, dl2), 18)), sc(one, -2))
xs = [mul(t2, Nn) for Nn in N1o] + [mul(dl, Nn) for Nn in N2o]
ys = [mul(t, Nn) for Nn in N2o] + [mul(dl2, Nn) for Nn in N1o]
pieces = [add(sc(add(x, y), 18), R, -1) for x in xs for y in ys]
assert all(p.get(Z, 0) == 0 for p in pieces), 'constant term must vanish at p*'
def lin(p): return [p.get(tuple(1 if j == i else 0 for j in range(4)), Fr(0)) for i in range(4)]
Lk = [lin(p) for p in pieces]
Ck = [sum(abs(v) for k, v in p.items() if sum(k) == 2) for p in pieces]
assert all(sum(k) <= 2 for p in pieces for k in p)
C = max(Ck)
G = np.array([[float(v) for v in l] for l in Lk])
K = len(pieces); cs = []
for m in range(4):
    for s in (1, -1):
        # variables theta (K), u (3 abs vars for free coords), minimise s*G[:,m].theta + sum u, u >= +-G[:,j].theta
        free = [j for j in range(4) if j != m]
        c = np.r_[s * G[:, m], np.ones(3)]
        Aub = []; bub = []
        for q, j in enumerate(free):
            row = np.r_[G[:, j], np.zeros(3)]; row[K + q] = -1; Aub.append(row); bub.append(0)
            row = np.r_[-G[:, j], np.zeros(3)]; row[K + q] = -1; Aub.append(row); bub.append(0)
        Aeq = [np.r_[np.ones(K), np.zeros(3)]]
        r = linprog(c, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq), b_eq=[1], bounds=[(0, None)] * K + [(None, None)] * 3, method='highs')
        th = [Fr(x).limit_denominator(1000) if x > 1e-12 else Fr(0) for x in r.x[:K]]
        tot = sum(th); th = [x / tot for x in th]
        comb = [sum(th[k] * Lk[k][i] for k in range(K)) for i in range(4)]
        val = s * comb[m] + sum(abs(comb[j]) for j in free)          # exact max over the face
        cs.append(val)
        print(json.dumps({'face': [m, s], 'lp_value': float(r.fun), 'exact_value': str(val), 'support': [k for k in range(K) if th[k] != 0]}))
cmin = -max(cs)
ok = (-cmin + C * rho) < 0 and cmin > 0
print(json.dumps({'c (min over faces)': str(cmin), 'C': str(C), 'rho': str(rho), '-c + C rho': str(-cmin + C * rho), 'certified': ok}))
sys.exit(0 if ok else 1)   # fail-closed
