"""Exact arithmetic in Q(sqrt6): element = (p, q) meaning p + q*sqrt(6), p, q Fractions."""
from fractions import Fraction as F
R6 = 6
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def mul(x, y): return (x[0] * y[0] + R6 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def scal(c, x): return (c * x[0], c * x[1])
def sign(x):
    """exact sign of p + q sqrt6"""
    p, q = x
    if q == 0: return (p > 0) - (p < 0)
    if p == 0: return (q > 0) - (q < 0)
    if (p > 0) == (q > 0): return 1 if p > 0 else -1
    # opposite signs: compare p^2 with 6 q^2
    d = p * p - R6 * q * q
    if d == 0: return 0            # impossible for q != 0 (sqrt6 irrational) but keep exact
    return (1 if p > 0 else -1) if d > 0 else (1 if q > 0 else -1)
def rat(c): return (F(c), F(0))
def to_float(x): return float(x[0]) + float(x[1]) * 6 ** 0.5
