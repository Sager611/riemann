#!/usr/bin/env python3
"""kemit (agent kern): emit Lean terms for T4-format certificate trees over Kern.KQ (KT4Core)."""
from fractions import Fraction as Fr
from t4parse import Leaf, Node, QF

def kq_frac(x):
    """KQ literal (KQCore semantics: KQ.mk1 p n e = (p - n) / 2^e) of a dyadic rational."""
    x = Fr(x)
    p, d = x.numerator, x.denominator
    e = d.bit_length() - 1
    if d != 1 << e:
        raise ValueError('non-dyadic literal %s' % x)
    if d == 1:
        return 'KQ.nat %d' % p if p >= 0 else 'KQ.negNat %d' % (-p)
    return 'KQ.mk1 %d %d %d' % (max(p, 0), max(-p, 0), e)

def kq_int(v, den):
    """KQ literal of v / den for den a power of two."""
    return kq_frac(Fr(v, den))

def cand(v, den=2 ** 28):
    return '⟨' + ', '.join('(' + kq_int(x, den if q else 1) + ')' for x, q in zip(v, QF)) + '⟩'

def tree(t, den=2 ** 28):
    out = []
    st = [t]
    # iterative preorder emission to avoid recursion limits
    def rec(t):
        if isinstance(t, Leaf):
            return '(.leaf ' + cand(t.a, den) + ' ' + cand(t.b, den) + ')'
        return '(.node %d %s %s)' % (t.ax, rec(t.l), rec(t.r))
    return rec(t)

def tmat(vals):
    return '⟨' + ', '.join('(' + kq_frac(v) + ')' for v in vals) + '⟩'

T3C = [Fr(1), Fr(-5200308914369309, 9007199254740992), Fr(-3677173697615391, 9007199254740992),
       Fr(5200308914369309, 4503599627370496), Fr(-114911678050481, 281474976710656),
       Fr(2757880273211543, 2251799813685248)]
T3H = [Fr(1), Fr(-5200308914369309, 9007199254740992), Fr(-1838586848807695, 4503599627370496),
       Fr(5200308914369309, 4503599627370496), Fr(-114911678050481, 281474976710656),
       Fr(2757880273211543, 2251799813685248)]
