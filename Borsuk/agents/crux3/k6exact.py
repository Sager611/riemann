#!/usr/bin/env python3
"""k6exact.py (agent crux3): EXACT admissible crux4 set realising a K6 in the refined (and the coarse) sign-class quotient.
1) re-solve the K6 pattern (upper triangle U, lower triangle L of refined pieces) with strict margins (non-edge distances <= 1 - 1e-5,
   pieces with margin 1e-4, Omega with margin 1e-6) by multistart SLSQP;
2) rationalise: a' = round(a, 1e-12); unit vector u = (b - a)/|b - a| replaced by an exact rational unit vector (inverse stereographic
   projection of a rational point), b' = a' + u'  => every edge pair at distance exactly 1;
3) verify everything with Fractions: points in Omega = B(0, 1/sqrt3) cap_i B(q_i, 1) cap {x4 <= 1/2}, all distances <= 1, edge pairs = 1,
   each point in its closed piece (signs of the barycentric coordinates mu and of x4, nearest-vertex order), contacts q_i = (1/3)(+-1,+-1,+-1).
Usage: k6exact.py 'F0,1,F1,2,F2,0' 'F1,3,F2,1,F3,2' NSTART OUT.json"""
import sys, json, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
U = [s.strip() for s in sys.argv[1].split(';')]; L = [s.strip() for s in sys.argv[2].split(';')]; NST = int(sys.argv[3]); OUT = sys.argv[4]
rng = np.random.default_rng(7)
r = 1 / 3; RHO0 = 0.05; M0 = 1e-4; GAPN = 1e-5; GAPO = 1e-6
S4 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float); Q = np.c_[S4 / 3, np.zeros(4)]
Minv = np.linalg.inv(np.vstack([Q[:, :3].T, np.ones(4)]))
def mu(v): return Minv @ np.r_[v[:3], 1.0]
def omega(v): return np.r_[r - v @ v, 1 - np.sum((Q - v) ** 2, 1), 0.5 - v[3]]
def conds(name):
    if name.startswith('P'):
        k = int(name[1]); return [np.eye(4)[m] for m in range(4)] + [np.eye(4)[k] - np.eye(4)[j] for j in range(4) if j != k]
    if name.startswith('F'):
        i, j = int(name[1]), int(name[3])
        return [-np.eye(4)[i]] + [np.eye(4)[m] for m in range(4) if m != i] + [np.eye(4)[j] - np.eye(4)[l] for l in range(4) if l not in (i, j)]
    i, j, a = int(name[1]), int(name[2]), int(name[4]); b = [m for m in range(4) if m not in (i, j, a)][0]
    return [-np.eye(4)[i], -np.eye(4)[j], np.eye(4)[a], np.eye(4)[b], np.eye(4)[a] - np.eye(4)[b]]
def incl(name, h, v):
    m = mu(v); return np.r_[[c @ m - M0 for c in conds(name)], h * v[3] - M0, np.sum((Q - v) ** 2, 1) - (RHO0 + M0) ** 2]
V = [(n, 1) for n in U] + [(n, -1) for n in L]
E = list(itertools.combinations(range(6), 2)); npts = 30; owner = []
for i, j in E: owner += [i, j]
def sample_in(name, h, n=6000):
    X = rng.normal(size=(n, 4)) * 0.35; X[:, 3] = h * np.abs(X[:, 3])
    return [x for x in X if np.min(omega(x)) > 1e-6 and np.min(incl(name, h, x)) > 0]
S = {k: sample_in(*V[k]) for k in range(6)}
eset = {(2 * e, 2 * e + 1) for e in range(15)}
def cons_in(w):
    P = w.reshape(npts, 4); out = []
    for k in range(npts):
        out += [omega(P[k]) - GAPO, incl(*V[owner[k]], P[k]), (1 - GAPN) ** 2 - np.sum((Q - P[k]) ** 2, 1)]
    D2 = np.sum((P[:, None] - P[None]) ** 2, 2)
    out.append(np.array([(1 - GAPN) ** 2 - D2[a, b] for a, b in itertools.combinations(range(npts), 2) if (a, b) not in eset]))
    return np.concatenate(out)
def cons_eq(w):
    P = w.reshape(npts, 4); return np.array([np.sum((P[2 * e] - P[2 * e + 1]) ** 2) - 1 for e in range(15)])
sol = None
for t in range(NST):
    w0 = np.concatenate([S[owner[k]][rng.integers(len(S[owner[k]]))] for k in range(npts)])
    res = minimize(lambda w: 0.0, w0, constraints=[{'type': 'eq', 'fun': cons_eq}, {'type': 'ineq', 'fun': cons_in}], method='SLSQP',
                   options={'maxiter': 600, 'ftol': 1e-13})
    if np.max(np.abs(cons_eq(res.x))) < 1e-11 and np.min(cons_in(res.x)) >= -1e-13:
        sol = res.x.reshape(npts, 4); print('numerical solution found at start', t, flush=True); break
if sol is None: print('NO strict solution'); sys.exit(1)
# rationalise
DEN = 10 ** 12
def rat(x): return [Fr(int(round(v * DEN)), DEN) for v in x]
def rat_unit(u):
    # inverse stereographic projection from (0,0,0,1): u = (2t, |t|^2 - 1)/(|t|^2 + 1); choose pole to avoid u4 ~ 1
    sgn = 1 if u[3] < 0.5 else -1
    v = np.array(u, float); v[3] *= sgn
    t = v[:3] / (1 - v[3]); tq = [Fr(int(round(c * DEN)), DEN) for c in t]
    n2 = sum(c * c for c in tq); w = [2 * c / (n2 + 1) for c in tq] + [(n2 - 1) / (n2 + 1)]
    w[3] *= sgn
    return w
X = []
for e in range(15):
    a = sol[2 * e]; b = sol[2 * e + 1]; u = (b - a) / np.linalg.norm(b - a)
    ar = rat(a); ur = rat_unit(u); br = [ar[k] + ur[k] for k in range(4)]
    X += [ar, br]
third = Fr(1, 3); Qr = [[Fr(s, 3) for s in row] + [Fr(0)] for row in [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]]
def d2(x, y): return sum((p - q) ** 2 for p, q in zip(x, y))
Minv_r = None
# exact barycentric coordinates: solve [q_1..q_4; 1 1 1 1] mu = [y; 1] with Fractions (Cramer via Gaussian elimination)
def mu_r(x):
    A = [[Qr[j][i] for j in range(4)] + [x[i]] for i in range(3)] + [[Fr(1)] * 4 + [Fr(1)]]
    n = 4
    for c in range(n):
        p = next(rw for rw in range(c, n) if A[rw][c] != 0); A[c], A[p] = A[p], A[c]
        for rw in range(n):
            if rw != c and A[rw][c] != 0:
                f = A[rw][c] / A[c][c]; A[rw] = [A[rw][k] - f * A[c][k] for k in range(n + 1)]
    return [A[i][n] / A[i][i] for i in range(n)]
def in_piece(name, h, x):
    m = mu_r(x)
    if any(d2(x, q) < Fr(1, 400) for q in Qr): return False     # outside the caps B(q, 0.05): 0.05^2 = 1/400
    if h * x[3] < 0: return False
    if name.startswith('P'):
        k = int(name[1]); return all(v >= 0 for v in m) and all(m[k] >= m[j] for j in range(4))
    if name.startswith('F'):
        i, j = int(name[1]), int(name[3])
        return m[i] <= 0 and all(m[k] >= 0 for k in range(4) if k != i) and all(m[j] >= m[l] for l in range(4) if l not in (i, j))
    i, j, a = int(name[1]), int(name[2]), int(name[4]); b = [k for k in range(4) if k not in (i, j, a)][0]
    return m[i] <= 0 and m[j] <= 0 and m[a] >= 0 and m[b] >= 0 and m[a] >= m[b]
allpts = Qr + X
ok_omega = all(sum(c * c for c in x) <= third and all(d2(x, q) <= 1 for q in Qr) and x[3] <= Fr(1, 2) for x in allpts)
maxd2 = max(d2(x, y) for x, y in itertools.combinations(allpts, 2))
ok_edges = all(d2(X[2 * e], X[2 * e + 1]) == 1 for e in range(15))
ok_pieces = all(in_piece(*V[owner[k]], X[k]) for k in range(npts))
coarse = lambda n, h: (n[0] + n[1] + ('' if n[0] == 'P' else '')) if False else n
print(json.dumps({'pattern': {'upper': U, 'lower': L}, 'all_in_Omega': ok_omega, 'max_distance_squared_le_1': maxd2 <= 1,
                  'max_d2_minus_1': float(maxd2 - 1), 'edges_exactly_1': ok_edges, 'points_in_their_pieces': ok_pieces}), flush=True)
json.dump({'contacts': [[str(c) for c in q] for q in Qr], 'points': [[str(c) for c in x] for x in X],
           'piece_of_point': [V[owner[k]][0] + ('+' if V[owner[k]][1] > 0 else '-') for k in range(npts)],
           'edges': [[2 * e, 2 * e + 1] for e in range(15)]}, open(OUT, 'w'))
