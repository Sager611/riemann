#!/usr/bin/env python3
"""ansatz_exact.py — find mu in K = Q(sqrt5) on the feasible range of ansatz.py such that D(mu) = N_a/2 - 3 kappa^2 is a
square in K; then x, y in K and the whole gadget has a Gram matrix over K.  Elements of K: pairs (u, v) = u + v sqrt5 with
u, v Fractions."""
import sys, json, math
from fractions import Fraction as Fr

class K:
    __slots__ = ('u', 'v')
    def __init__(s, u, v=0): s.u = Fr(u); s.v = Fr(v)
    def __add__(s, o): o = o if isinstance(o, K) else K(o); return K(s.u + o.u, s.v + o.v)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, K) else K(o); return K(s.u - o.u, s.v - o.v)
    def __rsub__(s, o): return K(o) - s
    def __mul__(s, o): o = o if isinstance(o, K) else K(o); return K(s.u * o.u + 5 * s.v * o.v, s.u * o.v + s.v * o.u)
    __rmul__ = __mul__
    def __neg__(s): return K(-s.u, -s.v)
    def __truediv__(s, o):
        o = o if isinstance(o, K) else K(o); n = o.u * o.u - 5 * o.v * o.v
        return s * K(o.u / n, -o.v / n)
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.u == o.u and s.v == o.v
    def sign(s):
        # sign of u + v sqrt5, exact
        a, b = s.u, s.v
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        # opposite signs: compare a^2 with 5 b^2
        if a > 0: return 1 if a * a > 5 * b * b else (-1 if a * a < 5 * b * b else 0)
        return 1 if 5 * b * b > a * a else (-1 if 5 * b * b < a * a else 0)
    def __float__(s): return float(s.u) + float(s.v) * math.sqrt(5)
    def __repr__(s): return '(%s)+(%s)√5' % (s.u, s.v)

def ratsqrt(q):
    if q < 0: return None
    n, d = q.numerator, q.denominator
    a, b = math.isqrt(n), math.isqrt(d)
    return Fr(a, b) if a * a == n and b * b == d else None

def ksqrt(z):
    """square root in K if it exists (sign chosen positive)"""
    if z == K(0): return K(0)
    Nz = z.u * z.u - 5 * z.v * z.v
    sN = ratsqrt(Nz)
    if sN is None: return None
    for cand in ((z.u + sN) / 2, (z.u - sN) / 2):
        a = ratsqrt(cand)
        if a is None or a == 0:
            if cand == 0 and z.v == 0:
                b2 = z.u / 5; b = ratsqrt(b2)
                if b is not None: return K(0, b)
            continue
        b = z.v / (2 * a)
        r = K(a, b)
        if r * r == z:
            return r if r.sign() > 0 else -r
    return None

Hh = K(Fr(5, 60), Fr(6, 60)); R2 = Fr(5, 12)
def D_of(mu):
    k = mu * Hh - K(Fr(1, 12))
    Na = K(R2) + Hh * (2 * mu - mu * mu)
    return Na * Fr(1, 2) - 3 * k * k, k, Na

if __name__ != '__main__':
    pass
else:
  found = []
  LO, HI = -0.3139, -0.1277
  for q in range(1, 61):
      for vnum in range(-q * 3, q * 3 + 1):
          v = Fr(vnum, q * 4)
          # u range so that mu in (LO, HI)
          ulo = math.floor((LO - float(v) * math.sqrt(5)) * q) - 1; uhi = math.ceil((HI - float(v) * math.sqrt(5)) * q) + 1
          for unum in range(ulo, uhi + 1):
              mu = K(Fr(unum, q), v)
              fm = float(mu)
              if not (LO < fm < HI): continue
              D, k, Na = D_of(mu)
              if D.sign() <= 0: continue
              s = ksqrt(D)
              if s is None: continue
              x = (-k + s) * Fr(1, 2); y = -k - x
              found.append({'mu': repr(mu), 'mu_f': fm, 'x': repr(x), 'y': repr(y), 'kappa': repr(k)})
              if len(found) >= 6: break
          if len(found) >= 6: break
      if len(found) >= 6: break
  print(json.dumps({'found': found}, indent=0))
