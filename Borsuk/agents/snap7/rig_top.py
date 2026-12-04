#!/usr/bin/env python3
"""snap7 rig_top: RIGOROUS check that one homothety realises the SNAP+ reduction at the regular top of row m onto a k-face.
Setting (any n >= m - 1): contacts p_1..p_m = unit regular simplex centred at o = 0, R^2 = top(m) = (m-1)/(2m); G = {p_1..p_k};
o_G = centroid of G; Omega = B(0, R) cap_i B(p_i, 1) (contains every compact K of diameter 1 with smallest ball B(0, R) and these
contacts). Homothety sigma(x) = c + lam x with c = o_G + g (o - o_G) = (1 - g) o_G, rational lam, g >= 0. Claims:
 (i)  sigma(Omega) in B(o_G, R_G), R_G^2 = top(k):  sufficient: g d_G + lam R <= R_G  (|g(o - o_G) + lam x| <= g d_G + lam R);
 (ii) |p - sigma(x)| <= 1 for p in G, x in Omega:  lam^2 max_{x in Omega} |x - q_p|^2 <= 1, q_p = (p - c)/lam, bounded by the
      Lagrangian dual B(mu, nu) >= max_{y in proj Omega} min_j L_j(y) >= max_{x in Omega} |x - q|^2 (projection to span Delta; see SNAP7.md).
Exact rational arithmetic in the Gram basis p_1..p_{m-1}; (mu, nu) from a numerical dual solve, rounded to rationals.
Then K' = sigma(K) cup G is a row-k set with smallest ball B(o_G, R_G), r_J = top(k), and t(K) <= t(J)/lam.
Usage: rig_top.py m k lam g     (lam, g decimal strings)"""
import sys, numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize
m, k = int(sys.argv[1]), int(sys.argv[2]); lam = F(sys.argv[3]); g = F(sys.argv[4])
R2 = F(m - 1, 2 * m); off = R2 - F(1, 2); D = m - 1
Gm = [[R2 if i == j else off for j in range(D)] for i in range(D)]
def vec_p(i):                        # contact p_i (0-based) in the basis p_1..p_{m-1}; p_m = -sum
    return [F(1) if j == i else F(0) for j in range(D)] if i < D else [F(-1)] * D
P = [vec_p(i) for i in range(m)]
dot = lambda u, v: sum(u[i] * Gm[i][j] * v[j] for i in range(D) for j in range(D) if u[i] and v[j])
add = lambda u, v: [a + b for a, b in zip(u, v)]; sc = lambda s, u: [s * a for a in u]
oG = sc(F(1, k), [sum(P[i][j] for i in range(k)) for j in range(D)])
dG2 = dot(oG, oG); RG2 = R2 - dG2
assert RG2 == F(k - 1, 2 * k), 'R_G^2 != top(k)'
c = sc(1 - g, oG)
ok = True
# (i): g dG + lam R <= RG  (g >= 0, lam > 0): compare squares exactly: A + 2 g lam sqrt(dG2 R2) <= RG2 with A = g^2 dG2 + lam^2 R2
A = g * g * dG2 + lam * lam * R2; rhs = RG2 - A
ci = g >= 0 and rhs >= 0 and 4 * g * g * lam * lam * dG2 * R2 <= rhs * rhs
print('(i)  g*d_G + lam*R <= R_G :', ci, ' [slack^2 terms: rhs = %.3e]' % float(rhs)); ok &= ci
# (ii) for each p in G
Gf = np.array([[float(x) for x in row] for row in Gm]); Pf = np.array([[float(x) for x in p] for p in P])
def B_exact(q, mu, nu):
    """max_y [sum_j mu_j L_j(y) - sum_i nu_i g_i(y)], j, i over {ball} + contacts; exact"""
    qq = dot(q, q)
    Aconst = mu[0] * (R2 + qq) + sum(mu[1 + i] * (1 + qq - R2) for i in range(m))
    b = add(sc(-2 * mu[0], q), [sum(2 * mu[1 + i] * (P[i][j] - q[j]) for i in range(m)) for j in range(D)])
    N = sum(nu)
    lin = add(b, [sum(2 * nu[1 + i] * P[i][j] for i in range(m)) for j in range(D)])
    const = Aconst + nu[0] * R2 - sum(nu[1 + i] * (R2 - 1) for i in range(m))
    # max of const + <lin, y> - N |y|^2 where <lin, y> means the vector lin is given in COVECTOR form? lin is a coordinate vector u
    # with <u, y>_Gram; maximiser y = u/(2N): value const + <u,u>/(4N)
    return const + dot(lin, lin) / (4 * N)
for pi in range(k):
    p = P[pi]; q = sc(1 / lam, add(p, sc(-1, c)))
    qf = np.array([float(x) for x in q])
    def Bf(z):
        mu = np.abs(z[:m + 1]); mu = mu / mu.sum(); nu = np.abs(z[m + 1:]) + 1e-12
        qq = qf @ Gf @ qf
        Ac = mu[0] * (float(R2) + qq) + (mu[1:] * (1 + qq - float(R2))).sum()
        b = -2 * mu[0] * qf + 2 * (mu[1:, None] * (Pf - qf)).sum(0)
        N = nu.sum(); lin = b + 2 * (nu[1:, None] * Pf).sum(0)
        return Ac + nu[0] * float(R2) - (nu[1:] * (float(R2) - 1)).sum() + lin @ Gf @ lin / (4 * N)
    best = None
    for s in range(20):
        z0 = np.random.default_rng(s).uniform(0.01, 1, 2 * m + 2)
        res = minimize(Bf, z0, method='Nelder-Mead', options={'maxiter': 40000, 'xatol': 1e-12, 'fatol': 1e-14})
        res = minimize(Bf, res.x, method='Powell', options={'maxiter': 40000, 'xtol': 1e-12, 'ftol': 1e-15})
        if best is None or res.fun < best.fun: best = res
    z = best.x; mu = np.abs(z[:m + 1]); mu = mu / mu.sum(); nu = np.abs(z[m + 1:]) + 1e-12
    muF = [F(int(round(x * 10 ** 12)), 10 ** 12) for x in mu]; muF[0] += 1 - sum(muF)          # exact simplex
    nuF = [F(int(round(x * 10 ** 12)) + 1, 10 ** 12) for x in nu]
    assert all(x >= 0 for x in muF) and sum(muF) == 1 and all(x > 0 for x in nuF)
    Bv = B_exact(q, muF, nuF)
    cii = lam * lam * Bv <= 1
    print('(ii) p_%d: lam^2 * B = %.9f <= 1 : %s  (numerical dual min %.9f)' % (pi + 1, float(lam * lam * Bv), cii, float(lam) ** 2 * best.fun)); ok &= cii
print('CERTIFIED: t(K) <= T_k/%s for every row-%d set at its top (onto the %d-face)' % (lam, m, k) if ok else 'NOT CERTIFIED')
