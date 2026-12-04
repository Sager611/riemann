"""Exact arithmetic in K = Q(sqrt6, sqrt21): element = 4-tuple of Fractions over basis (1, r6, r21, r126), r126 = r6*r21.
Zero test exact; sign by rigorous rational interval enclosure of the square roots (precision doubled until decided)."""
from fractions import Fraction as F
from math import isqrt
def el(a=0, b=0, c=0, d=0): return (F(a), F(b), F(c), F(d))
def add(x, y): return tuple(p + q for p, q in zip(x, y))
def sub(x, y): return tuple(p - q for p, q in zip(x, y))
def scal(k, x): k = F(k); return tuple(k * p for p in x)
def mul(x, y):
    a, b, c, d = x; e, f, g, h = y
    # 1*1=1, r6*r6=6, r21*r21=21, r126*r126=126, r6*r21=r126, r6*r126=6 r21, r21*r126=21 r6
    one = a * e + 6 * b * f + 21 * c * g + 126 * d * h
    r6 = a * f + b * e + 21 * (c * h + d * g)
    r21 = a * g + c * e + 6 * (b * h + d * f)
    r126 = a * h + d * e + b * g + c * f
    return (one, r6, r21, r126)
def _sqrt_bounds(n, bits):
    s = isqrt(n << (2 * bits)); return F(s, 1 << bits), F(s + 1, 1 << bits)
def sign(x):
    if all(p == 0 for p in x): return 0
    bits = 64
    while True:
        lo6, hi6 = _sqrt_bounds(6, bits); lo21, hi21 = _sqrt_bounds(21, bits); lo126, hi126 = _sqrt_bounds(126, bits)
        a, b, c, d = x
        def rng(coef, lo, hi): return (coef * lo, coef * hi) if coef >= 0 else (coef * hi, coef * lo)
        L = a; H = a
        for coef, lo, hi in ((b, lo6, hi6), (c, lo21, hi21), (d, lo126, hi126)):
            l, h = rng(coef, lo, hi); L += l; H += h
        if L > 0: return 1
        if H < 0: return -1
        bits *= 2
        if bits > 4096: raise RuntimeError('sign undecided (element should be nonzero)')
def to_float(x): return float(x[0]) + float(x[1]) * 6 ** 0.5 + float(x[2]) * 21 ** 0.5 + float(x[3]) * 126 ** 0.5
def to_str(x): return [str(p) for p in x]
