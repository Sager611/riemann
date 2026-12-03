
# fanwit: exact checks of the crux non-attainment constructions K_rho = contacts U S_rho (3-sphere of radius rho at the circumcentre)
# Claim: with the central fan of the frame below, (i) every contact lies strictly inside its own cell, (ii) every generator w_a = -v_a
# (a != t) of contact t's cell has <p_t_hat, w_a> >= m_t, and (iii) r + rho^2 - 2 sqrt(r) rho m < (10/3) rho^2, so every point x of
# B(0, rho) in contact t's cell has |p_t - x| < rho sqrt(10/3) (the sphere's own cell diameter).  Exact arithmetic (sympy).
import sympy as sp, json, sys, math
import numpy as np
from scipy.optimize import minimize

def check(name, V, P, r, rho):
    # V: 5 frame vectors (sympy), P: contacts (sympy), all exact
    ok = True
    G = sp.Matrix(5,5, lambda i,j: sp.nsimplify(sp.simplify(V[i].dot(V[j]))))
    for i in range(5):
        for j in range(5):
            target = 1 if i==j else sp.Rational(-1,4)
            if sp.simplify(G[i,j]-target) != 0: ok=False; print(name, "frame Gram fails", i, j, G[i,j])
    m_all = []
    for t, p in enumerate(P):
        nr = sp.sqrt(sp.simplify(p.dot(p)))
        if sp.simplify(nr**2 - r) != 0: ok=False; print(name,"contact not on sphere", t)
        ph = p/nr
        s_own = sp.simplify(ph.dot(V[t]))
        for a in range(5):
            if a==t: continue
            d = sp.simplify(s_own - ph.dot(V[a]))
            if not (d > 0): ok=False; print(name,"contact",t,"not strictly inside (vs",a,")", d)
        m = min([sp.simplify(-ph.dot(V[a])) for a in range(5) if a!=t], key=lambda e: float(e))
        m_all.append(m)
        if not (m >= 0): ok=False; print(name,"generator bound negative", t, m)
        lhs = sp.simplify(r + rho**2 - 2*sp.sqrt(r)*rho*m)
        rhs = sp.Rational(10,3)*rho**2
        if not (sp.simplify(rhs - lhs) > 0): ok=False; print(name,"contact-sphere bound fails", t)
    # admissibility: |p_t - x| <= sqrt(r) + rho <= 1, contacts pairwise <= 1
    if not (sp.simplify(1 - sp.sqrt(r) - rho) >= 0): ok=False; print(name,"sphere too big")
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            d2 = sp.simplify((P[i]-P[j]).dot(P[i]-P[j]))
            if not (d2 <= 1): ok=False; print(name,"contacts too far", i, j, d2)
    lvl = rho*sp.sqrt(sp.Rational(10,3))
    print("%s: %s ; level rho*sqrt(10/3) = %.6f ; min generator bound m = %s ~ %.5f ; margin (10/3)rho^2 - max lhs = %.5f" % (
        name, "ALL CHECKS PASS" if ok else "FAIL", float(lvl), str(min(m_all,key=float)), float(min(m_all,key=float)),
        float(sp.Rational(10,3)*rho**2 - (r + rho**2 - 2*sp.sqrt(r)*rho*min(m_all,key=float)))))
    return ok

s = sp.sqrt
# --- three contacts, r = 1/3 (unit equilateral triangle) ---
r3 = sp.Rational(1,3); rho3 = 1 - 1/s(3)
c = [sp.Integer(1), sp.Rational(-1,2), sp.Rational(-1,2)]; sn = [0, s(3)/2, -s(3)/2]
V3 = [sp.Matrix([s(sp.Rational(5,6))*c[i], s(sp.Rational(5,6))*sn[i], 1/s(6), 0]) for i in range(3)]
V3 += [sp.Matrix([0,0,-3/(2*s(6)), s(sp.Rational(5,8))]), sp.Matrix([0,0,-3/(2*s(6)), -s(sp.Rational(5,8))])]
P3 = [sp.Matrix([c[i]/s(3), sn[i]/s(3), 0, 0]) for i in range(3)]
ok3 = check("3-contact crux r=1/3", V3, P3, r3, rho3)
# --- four regular contacts, r = 1/3 ---
r4 = sp.Rational(1,3); rho4 = 1 - 1/s(3)
T = [sp.Matrix([1,1,1]), sp.Matrix([1,-1,-1]), sp.Matrix([-1,1,-1]), sp.Matrix([-1,-1,1])]
T = [t/s(3) for t in T]                      # regular tetrahedron directions in R^3, <t_a,t_b> = -1/3
n = sp.Matrix([0,0,0,1])
V4 = [n] + [sp.Matrix([*(s(15)/4*T[a]), -sp.Rational(1,4)]) for a in range(4)]
P4 = [sp.Matrix([*(T[a]/s(3)), 0]) for a in range(4)]
ok4 = check("4 regular contacts r=1/3", V4, P4 + [None][:0], r4, rho4) if False else None
# contacts are only 4; cells 1..4 hold them; adapt: map contact a -> cell a+1
def check4():
    ok = True
    for a in range(4):
        p = P4[a]; ph = p/s(sp.simplify(p.dot(p)))
        own = sp.simplify(ph.dot(V4[a+1]))
        for b in range(5):
            if b==a+1: continue
            if not (sp.simplify(own - ph.dot(V4[b])) > 0): ok=False; print("4c: not inside", a, b)
        m = min([sp.simplify(-ph.dot(V4[b])) for b in range(5) if b!=a+1], key=float)
        lhs = sp.simplify(r4 + rho4**2 - 2*s(r4)*rho4*m); rhs = sp.Rational(10,3)*rho4**2
        if not (sp.simplify(rhs-lhs) > 0): ok=False; print("4c: bound fails", a)
    G = [[sp.simplify(V4[i].dot(V4[j])) for j in range(5)] for i in range(5)]
    for i in range(5):
        for j in range(5):
            if sp.simplify(G[i][j] - (1 if i==j else sp.Rational(-1,4))) != 0: ok=False; print("4c gram", i, j)
    for i in range(4):
        for j in range(i+1,4):
            if not (sp.simplify((P4[i]-P4[j]).dot(P4[i]-P4[j])) <= 1): ok=False
    print("4 regular contacts r=1/3:", "ALL CHECKS PASS" if ok else "FAIL", "; m =", m, "~", float(m), "; level", float(rho4*s(sp.Rational(10,3))))
    return ok
ok4 = check4()
# --- five regular contacts, r in {3/10, 9/25, 37/100, 3/8} ---
U5 = None
E = sp.eye(5) - sp.Rational(1,5)*sp.ones(5,5)
# explicit orthonormal basis of 1^perp (Helmert)
H = []
for k in range(1,5):
    v = sp.Matrix([1]*k + [-k] + [0]*(4-k)); H.append(v/s(k*(k+1)))
Bm = sp.Matrix.hstack(*H)               # 5x4
U5 = [ (E.row(t)*Bm).T * s(5)/2 for t in range(5)]
ok5 = True
for rr in [sp.Rational(3,10), sp.Rational(9,25), sp.Rational(37,100), sp.Rational(3,8)]:
    rho = 1 - s(rr)
    P5 = [s(rr)*U5[t] for t in range(5)]
    ok5 &= check("5 regular contacts r=%s" % rr, U5, P5, rr, rho)
print("SUMMARY:", ok3, ok4, ok5)

