#!/usr/bin/env python3
"""Pilot P2 (agent kern): kernel micro-benchmarks (Rat vs Int chains, Nat.sqrt, sqrtUp, GbQ, leafVal)."""
import random
random.seed(1)
D = 2 ** 28
def q(n, d=D):
    return '(%d / %d : ℚ)' % (n, d)
L = ['import L7T4', 'open T4Red T4Red.L6 T4Chk', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernMicro']
# 1. Nat.sqrt of a 130-bit number
n = 2 ** 130 + 987654321
L.append('theorem sq1 : Nat.sqrt %d < 2 ^ 66 := by decide +kernel' % n)
# 2. sqrtUp of a dyadic rational
L.append('theorem sq2 : sqrtUp (%s) < 100 := by decide +kernel' % q(123456789123, 2 ** 40))
# 3. Rat chain of 200 ops: ((x1*x2 + x3)*x4 - x5) ...
vals = [random.randint(-2 ** 28, 2 ** 28) for _ in range(201)]
e = q(vals[0])
for i in range(1, 201):
    op = '*' if i % 2 == 1 else '+'
    e = '(%s %s %s)' % (e, op, q(vals[i]))
    if i % 4 == 0:
        e = '(%s / %s)' % (e, q(abs(vals[i]) + 1))
L.append('def rchain : ℚ := ' + e)
L.append('theorem rc : rchain < 10 ^ 600 := by decide +kernel')
# 4. Int chain of 200 ops (same shape, numerators only, no division)
e = '(%d : ℤ)' % vals[0]
for i in range(1, 201):
    op = '*' if i % 2 == 1 else '+'
    e = '(%s %s (%d : ℤ))' % (e, op, vals[i])
    if i % 4 == 0:
        e = '(%s / (%d : ℤ))' % (e, abs(vals[i]) + 1)
L.append('def ichain : ℤ := ' + e)
L.append('theorem ic : ichain < 10 ^ 600 := by decide +kernel')
# 5. Rat chain with plain dyadics, no division (only + and *), to isolate normalization cost
e = q(vals[0])
for i in range(1, 201):
    op = '*' if i % 2 == 1 else '+'
    e = '(%s %s %s)' % (e, op, q(vals[i]))
L.append('def rchain2 : ℚ := ' + e)
L.append('theorem rc2 : rchain2 < 10 ^ 2000 := by decide +kernel')
L.append('end KernMicro')
print('\n'.join(L))
