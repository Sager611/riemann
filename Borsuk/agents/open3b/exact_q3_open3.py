"""open3/exact_cex.py - EXACT counterexample to Lemma X (TRI2) at the three-contact crux (agent open3).
All coordinates in Q(sqrt3) (pairs of Fractions a + b*sqrt3).  Construction: see Borsuk/agents/open3/LEMMA_X_FALSE.md.
Checks (exact): every point in the closed ball B(0, 1/sqrt3); every pair at distance <= 1; edge list; contacts form the
unit triangle; and TRI2 fails: for every ordered contact pair (P, Q), every j' - j in {1, 2, 3} and every rotation alpha,
some edge joins N(P) n Q_j and N(Q) n Q_j' (coverage of the circle by half-open arcs, exact angle comparisons).
Usage: exact_cex.py [n L den]  (defaults 24 3 10000).  Writes open3/cex_points.txt (exact coordinates)."""
import sys, math
from fractions import Fraction as F
class Q3:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = q(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = q(o); return Q3(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return q(o) - s
    def __neg__(s): return Q3(-s.a, -s.b)
    def __mul__(s, o): o = q(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - 3 * s.b * s.b
        if n == 0: raise ZeroDivisionError
        return Q3(s.a / n, -s.b / n)
    def __truediv__(s, o): return s * q(o).inv()
    def __rtruediv__(s, o): return q(o) * s.inv()
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        d = a * a - 3 * b * b
        if a > 0: return 1 if d > 0 else -1   # a > 0 > b ; d != 0 since sqrt3 irrational
        return 1 if d < 0 else -1              # a < 0 < b
    def __float__(s): return float(s.a) + float(s.b) * math.sqrt(3)
    def __repr__(s): return f'({s.a})+({s.b})*s3'
def q(x): return x if isinstance(x, Q3) else Q3(x)
S3 = Q3(0, 1)
def vadd(u, v): return [x + y for x, y in zip(u, v)]
def vsub(u, v): return [x - y for x, y in zip(u, v)]
def vsc(c, u): return [c * x for x in u]
def dot(u, v):
    s = Q3(0)
    for x, y in zip(u, v): s = s + x * y
    return s
def cross2(u, v): return u[0] * v[1] - u[1] * v[0]
# contacts: p at 90 deg, q at 210, r at 330 on the circle of radius 1/sqrt3 (= sqrt3/3)
P2 = [[Q3(0), Q3(0, F(1, 3))], [Q3(F(-1, 2)), Q3(0, F(-1, 6))], [Q3(F(1, 2)), Q3(0, F(-1, 6))]]
def halfangle(m):  # cos, sin of 2*atan(m), m rational
    m = F(m); return (1 - m * m) / (1 + m * m), 2 * m / (1 + m * m)
def cos60plus(c, s): return Q3(c / 2, -s / 2)        # cos(theta + 60) = c/2 - (sqrt3/2) s
def cos60minus(c, s): return Q3(c / 2, s / 2)        # cos(60 - theta) = c/2 + (sqrt3/2) s
def param(k, plus, cs, g):
    """point of the cap of contact k: plus -> base = next contact, minus -> base = previous; theta given by (cos, sin);
    g = normalised b-vector (b = d g), exact."""
    w = P2[k]; wp = P2[(k + 1) % 3]; wm = P2[(k - 1) % 3]
    base, other = (wp, wm) if plus else (wm, wp)
    u0 = vsub(other, base)                              # unit (unit triangle)
    sgn = -cross2(u0, vsub(w, base)).sign()             # rotate away from w
    c, s = cs; s = s * sgn
    u = [u0[0] * c - u0[1] * s, u0[0] * s + u0[1] * c]
    d = 2 * cos60plus(*cs) / (1 + dot(g, g))
    return vadd(base, vsc(d, u)) + vsc(d, g)
def build(n=24, L=3, den=10000):
    t = 180.0 / n
    mT = [F(1, 9), F(3, 16), F(15, 58)][:L] if L == 3 else None
    mA = [F(1, 23), F(2, 15), F(2, 9)][:L] if L == 3 else None
    rho = [10.0, 10.93305, 11.30638]
    offs = [0.0, 17.0, 41.0]
    X = [P2[k] + [Q3(0), Q3(0)] for k in range(3)]; meta = [('c', k) for k in range(3)]
    for k in range(3):
        for l in range(L):
            csT = halfangle(mT[l]); csA = halfangle(mA[l])
            cT, sT = csT; cA, sA = csA
            # c_ll = cos(60 - thT - thA)
            C = cT * cA - sT * sA; S = sT * cA + cT * sA
            cll = cos60minus(C, S)
            gs = []
            for j in range(n):
                a = math.radians(offs[k] + l * 2 * t / L + 2 * t * j)
                gs.append([Q3(F(round(rho[l] * math.cos(a) * den), den)), Q3(F(round(rho[l] * math.sin(a) * den), den))])
            for j in range(n):
                g1, g2 = gs[j], gs[(j + 1) % n]
                det = cross2(g1, g2)
                # solve g1.h = -cll, g2.h = -cll
                h = [(-cll * g2[1] + cll * g1[1]) / det, (-g1[0] * cll + g2[0] * cll) / det]
                X.append(param(k, True, csT, g1)); meta.append(('T', k, l, j))
                X.append(param((k + 1) % 3, False, csA, h)); meta.append(('A', k, l, j))
    return X, meta
# ---- exact angle machinery for TRI2 ----
def half(v):  # 0 for angle in [0, 180), 1 for [180, 360)
    sy, sx = v[1].sign(), v[0].sign()
    return 0 if (sy > 0 or (sy == 0 and sx > 0)) else 1
def ang_lt(u, v):  # angle(u) < angle(v) in [0, 360)
    hu, hv = half(u), half(v)
    if hu != hv: return hu < hv
    return cross2(u, v).sign() > 0
def rot90(v, k):  # rotate by 90*k degrees (exact)
    k %= 4
    for _ in range(k): v = [-v[1], v[0]]
    return v
def tri2_fails(X):
    N = len(X); one = Q3(1)
    D = {}
    E = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            dd = vsub(X[i], X[j]); s = (dot(dd, dd) - one).sign()
            if s > 0: return None, ('distance > 1', i, j)
            if s == 0: E[i][j] = E[j][i] = True
    for i in range(N):
        if (dot(X[i], X[i]) - Q3(F(1, 3))).sign() > 0: return None, ('outside ball', i)
    b = [x[2:] for x in X]
    nz = [not (x[2].sign() == 0 and x[3].sign() == 0) for x in X]
    ok_all = True; report = []
    for Pc in range(3):
        for Qc in range(3):
            if Pc == Qc: continue
            NP_ = [y for y in range(3, N) if E[Pc][y] and nz[y]]; NQ_ = [z for z in range(3, N) if E[Qc][z] and nz[z]]
            edges = [(y, z) for y in NP_ for z in NQ_ if E[y][z]]
            for jq in (1, 2, 3):
                # blocked alpha: alpha in (phy - 90, phy] and alpha in (phz - 90(jq+1), phz - 90 jq]; arcs given by
                # (start vector, end vector), each of length <= 90; intersection of two such arcs
                arcs = []
                for (y, z) in edges:
                    # arc1 = (phy - 90, phy], arc2 = (phz - 90(jq+1), phz - 90 jq], both of length exactly 90 deg
                    s1, e1 = rot90(b[y], -1), b[y]; s2, e2 = rot90(b[z], -(jq + 1)), rot90(b[z], -jq)
                    # delta = angle(s1 -> s2) mod 360: [0, 90) -> (s2, e1];  (270, 360) -> (s1, e2];  else empty
                    if dot(s1, s2).sign() > 0:
                        arcs.append((s2, e1) if cross2(s1, s2).sign() >= 0 else (s1, e2))
                cov = covers(arcs)
                report.append(((Pc, Qc, jq), len(edges), len(arcs), cov))
                ok_all = ok_all and cov
    return ok_all, report
def covers(arcs):
    """do the half-open arcs (s, e] (each of length < 180) cover the circle?  exact sweep."""
    if not arcs: return False
    # a point v is uncovered iff no arc contains it; candidate uncovered points: each arc's start s itself (open end)
    # union covers circle iff every start point s_i is contained in some arc (s_j, e_j]  [standard for open-start arcs]
    def contains(A, v):
        s, e = A
        return cross2(s, v).sign() > 0 and cross2(v, e).sign() >= 0
    for A in arcs:
        if not any(contains(B, A[0]) for B in arcs): return False
    return True
if __name__ == '__main__':
    a = sys.argv[1:]
    n = int(a[0]) if a else 24; L = int(a[1]) if len(a) > 1 else 3; den = int(a[2]) if len(a) > 2 else 10000
    X, meta = build(n, L, den)
    print('points', len(X))
    ok, rep = tri2_fails(X)
    if ok is None: print('NOT ADMISSIBLE', rep); sys.exit(1)
    for r in rep: print(r)
    print('TRI2 FAILS (exact):', ok)
    # exact 3-colouring: contact k -> k; T-points of pair (k, k+1) (in N(p_k)) -> k+1; A-points (in N(p_{k+1})) -> k
    col = [m[1] if m[0] == 'c' else ((m[1] + 1) % 3 if m[0] == 'T' else m[1]) for m in meta]
    bad = 0; nedge = 0
    for i in range(len(X)):
        for j in range(i + 1, len(X)):
            dd = vsub(X[i], X[j])
            if (dot(dd, dd) - Q3(1)).sign() == 0:
                nedge += 1; bad += (col[i] == col[j])
    print('edges', nedge, 'monochromatic edges under the 3-colouring:', bad)
    with open('Borsuk/agents/open3/cex_points.txt', 'w') as f:
        f.write('# exact points a+b*sqrt3 per coordinate: x1 x2 x3 x4 as a1 b1 a2 b2 a3 b3 a4 b4; first 3 = contacts\n')
        for x, m in zip(X, meta): f.write(' '.join(f'{c.a} {c.b}' for c in x) + '  # ' + str(m) + '\n')
