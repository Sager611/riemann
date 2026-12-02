"""Certified lower bound for tetrahedron heights (agent p7cert, Lemma R step (b)).
Claim: if all six squared edges of a tetrahedron lie in [QLO, 1], then every height h satisfies h^2 >= C, i.e.
f(q) = det G3(q) - C det G2(q) > 0 on the box [QLO, 1]^6 (G3 = Gram(p1-p0, p2-p0, p3-p0), G2 = Gram(p1-p0, p2-p0); height of p3
over the face (0,1,2); the box is symmetric under relabelling, so this covers all four heights; det G2 > 0 checked too).
Exact rational branch and bound with the mean-value form. Usage: tet_height_cert.py QLO_NUM QLO_DEN C_NUM C_DEN"""
import sys, sympy as sp
from fractions import Fraction as F
qlo = F(int(sys.argv[1]), int(sys.argv[2])); C = F(int(sys.argv[3]), int(sys.argv[4]))
q = sp.symbols('q01 q02 q03 q12 q13 q23')
Q = {(0,1): q[0], (0,2): q[1], (0,3): q[2], (1,2): q[3], (1,3): q[4], (2,3): q[5]}
def qq(a, b): return 0 if a == b else Q[(min(a,b), max(a,b))]
def gram(idx): return sp.Matrix([[ (qq(0,i) + qq(0,j) - qq(i,j)) / 2 for j in idx] for i in idx])
f = sp.expand(gram([1,2,3]).det() - sp.Rational(C.numerator, C.denominator) * gram([1,2]).det())
g2 = sp.expand(gram([1,2]).det())
def poly_terms(expr):
    P = sp.Poly(expr, *q); return [(tuple(m), F(int(sp.fraction(c)[0]), int(sp.fraction(c)[1]))) for m, c in P.terms()]
FT = poly_terms(f); GT = [poly_terms(sp.diff(f, v)) for v in q]; G2T = poly_terms(g2)
def ipow(lo, hi, k):
    if k == 0: return (F(1), F(1))
    a, b = lo**k, hi**k
    if k % 2 == 0 and lo < 0 < hi: return (F(0), max(a, b))
    return (min(a, b), max(a, b))
def ieval(terms, box):
    lo = hi = F(0)
    for m, c in terms:
        pl, ph = F(1), F(1)
        for v, k in enumerate(m):
            if k:
                a, b = ipow(box[v][0], box[v][1], k)
                cands = [pl*a, pl*b, ph*a, ph*b]; pl, ph = min(cands), max(cands)
        if c >= 0: lo += c*pl; hi += c*ph
        else: lo += c*ph; hi += c*pl
    return lo, hi
def peval(terms, pt):
    s = F(0)
    for m, c in terms:
        t = c
        for v, k in enumerate(m): t *= pt[v]**k
        s += t
    return s
stack = [[(qlo, F(1))] * 6]; nbox = 0; maxdepth = 0
while stack:
    box = stack.pop(); nbox += 1
    mid = [(a + b) / 2 for a, b in box]
    fc = peval(FT, mid)
    if fc <= 0: raise SystemExit('FAIL: f <= 0 at box centre %s' % [float(x) for x in mid])
    slack = F(0); contrib = []
    for v in range(6):
        lo, hi = ieval(GT[v], box); m = max(abs(lo), abs(hi)); w = (box[v][1] - box[v][0]) / 2
        slack += m * w; contrib.append(m * w)
    if fc - slack > 0:
        g2lo, _ = ieval(G2T, box)
        if g2lo <= 0: raise SystemExit('FAIL: det G2 not certified positive')
        continue
    v = max(range(6), key=lambda i: contrib[i])
    a, b = box[v]; m_ = (a + b) / 2
    for half in ((a, m_), (m_, b)):
        nb = list(box); nb[v] = half; stack.append(nb)
print('CERTIFIED: every tetrahedron with squared edges in [%s, 1] has all heights^2 >= %s (%.6f); boxes %d' % (qlo, C, float(C), nbox))
