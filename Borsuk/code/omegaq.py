"""Rigorous enclosure of Tolmachev's H(u) over a dyadic u-box Q (Lemma omega of arXiv:2611.16775):
Omega_Q = B(0, sqrt(rho+)) ∩ ⋂_i B(Pbar_i, sqrt(1 - rho- + 2 E_i + |Pbar_i|^2)) ∩ {x4 <= 1/2}.
Interval arithmetic on the dyadic grid 2^-SH (integers), every operation rounded outward, square roots by math.isqrt.
Monotonicity (paper): h increases in u1 and decreases in u2 (paper indexing; here u[0], u[1]); a decreases in u3 and
increases in a0; for fixed bounds on a, b's bounds are affine decreasing in u4.  Here the plain interval evaluation is used
(valid, possibly looser).  Output data are rounded outward to doubles on the grid 2^-40 for cert3."""
from fractions import Fraction as Fr
import math
SH = 60
ONE = 1 << SH
class Iv:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None): s.lo = lo; s.hi = lo if hi is None else hi
    @staticmethod
    def of(x):
        q = Fr(x); lo = math.floor(q * ONE); hi = math.ceil(q * ONE); return Iv(lo, hi)
    def __add__(s, o): o = o if isinstance(o, Iv) else Iv.of(o); return Iv(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Iv) else Iv.of(o); return Iv(s.lo - o.hi, s.hi - o.lo)
    def __rsub__(s, o): return Iv.of(o) - s
    def __neg__(s): return Iv(-s.hi, -s.lo)
    def __mul__(s, o):
        o = o if isinstance(o, Iv) else Iv.of(o); p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return Iv(min(p) >> SH, -((-max(p)) >> SH))     # floor / ceil division by 2^SH
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, Iv) else Iv.of(o); assert o.lo > 0 or o.hi < 0
        q = [Fr(a * ONE, b) for a in (s.lo, s.hi) for b in (o.lo, o.hi)]
        return Iv(math.floor(min(q)), math.ceil(max(q)))
    def sqrt(s):
        lo = max(s.lo, 0); return Iv(math.isqrt(lo * ONE), (math.isqrt(s.hi * ONE - 1) + 1) if s.hi > 0 else 0)
    def maxz(s): return Iv(max(s.lo, 0), max(s.hi, 0))
    def f(s): return (s.lo / ONE, s.hi / ONE)
def hull(a, b): return Iv(min(a.lo, b.lo), max(a.hi, b.hi))
def H_box(ulo, uhi):
    """intervals for rho, and coordinates of P1, P2, P3 over the box ulo <= u <= uhi (componentwise)."""
    u = [Iv(math.floor(Fr(a) * ONE), math.ceil(Fr(b) * ONE)) for a, b in zip(ulo, uhi)]
    rho4 = Iv.of(Fr(2, 5)); third = Iv.of(Fr(1, 3)); c4 = Iv.of(Fr(5, 6))
    s1 = (rho4 - third).sqrt(); s2 = Iv.of(Fr(1, 12)).sqrt()
    t = u[0] * s1 - (Iv.of(1) - u[0]) * s2
    # rho = 1/3 + t|t| (monotone increasing in t)
    def tt(x): return x * abs(x)
    tl, th = t.lo / ONE, t.hi / ONE
    rho = Iv(math.floor((Fr(1, 3) + Fr(t.lo, ONE) * abs(Fr(t.lo, ONE))) * ONE) - 1, math.ceil((Fr(1, 3) + Fr(t.hi, ONE) * abs(Fr(t.hi, ONE))) * ONE) + 1)
    h = (Iv.of(1) - u[1]) * ((Iv.of(1) - c4) * rho).sqrt() + u[1] * t.maxz()
    tau = rho - h * h
    a0 = (Iv.of(1) - Iv.of(1) / (Iv.of(4) * tau)).maxz().sqrt()
    a = (Iv.of(1) - u[2]) * Iv.of(Fr(1, 2)) + u[2] * a0
    b = (Iv.of(1) - u[3]) * ((Iv.of(1) - a) * Iv.of(Fr(1, 2))).sqrt() + u[3] * a
    st = tau.sqrt()
    P1 = [st, Iv(0), h, Iv(0)]
    P2 = [st * (Iv.of(2) * a * a - Iv.of(1)), Iv.of(2) * st * a * (Iv.of(1) - a * a).maxz().sqrt(), h, Iv(0)]
    P3 = [st * (Iv.of(2) * b * b - Iv.of(1)), -(Iv.of(2) * st * b * (Iv.of(1) - b * b).maxz().sqrt()), h, Iv(0)]
    return rho, [P1, P2, P3]
def omega_Q(ulo, uhi, dig=40):
    """balls (centre, r2) of Omega_Q with centres on the 2^-dig grid and r2 rounded up (exact doubles)."""
    rho, Ps = H_box(ulo, uhi); D = 1 << dig
    rp = Fr(rho.hi, ONE); rm = Fr(rho.lo, ONE)
    balls = [((0.0, 0.0, 0.0, 0.0), math.ceil(rp * D) / D)]
    for Pi in Ps:
        cen = [Fr(round(Fr(c.lo + c.hi, 2 * ONE) * D), D) for c in Pi]            # grid centre
        e2 = sum(max(abs(Fr(c.lo, ONE) - m), abs(Fr(c.hi, ONE) - m)) ** 2 for c, m in zip(Pi, cen))
        E = Fr(math.isqrt(math.ceil(rp * e2 * D * D)) + 1, D)                     # E >= sqrt(rho+ * sum e^2)
        r2 = 1 - rm + 2 * E + sum(m * m for m in cen)
        balls.append((tuple(float(m) for m in cen), math.ceil(r2 * D) / D))
    return balls, (float(rm), float(rp))
if __name__ == '__main__':
    import sys, json
    b, rr = omega_Q([0.8, 0, 0, 0], [0.8 + 2 ** -6, 2 ** -6, 2 ** -6, 2 ** -6])
    print(json.dumps({'rho': rr, 'balls': b}))
