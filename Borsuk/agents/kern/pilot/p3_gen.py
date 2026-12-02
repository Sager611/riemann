#!/usr/bin/env python3
"""Pilot P3 (agent kern): kernel cost per arithmetic op for several number representations."""
import random
random.seed(2)
K = 1000
xs = [random.randint(-2 ** 28, 2 ** 28) for _ in range(K)]
ys = [random.randint(-2 ** 28, 2 ** 28) for _ in range(K)]
L = ['import Mathlib.Data.Rat.Floor', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP3']
# R: core Rat, dyadic values n / 2^28
L.append('def dotR : List (ℚ × ℚ) → ℚ\n  | [] => 0\n  | (a, b) :: t => a * b + dotR t')
L.append('def dR : List (ℚ × ℚ) := [' + ', '.join('((%d / 268435456 : ℚ), (%d / 268435456 : ℚ))' % (x, y) for x, y in zip(xs, ys)) + ']')
L.append('theorem tR : dotR dR ≠ 7 := by decide +kernel')
# I: Int
L.append('def dotI : List (ℤ × ℤ) → ℤ\n  | [] => 0\n  | (a, b) :: t => a * b + dotI t')
L.append('def dI : List (ℤ × ℤ) := [' + ', '.join('((%d : ℤ), (%d : ℤ))' % (x, y) for x, y in zip(xs, ys)) + ']')
L.append('theorem tI : dotI dI ≠ 7 := by decide +kernel')
# N: Nat-pair signed (p, n) meaning p - n
L.append('def mulN (a b : ℕ × ℕ) : ℕ × ℕ := (a.1 * b.1 + a.2 * b.2, a.1 * b.2 + a.2 * b.1)')
L.append('def addN (a b : ℕ × ℕ) : ℕ × ℕ := (a.1 + b.1, a.2 + b.2)')
L.append('def dotN : List ((ℕ × ℕ) × (ℕ × ℕ)) → ℕ × ℕ\n  | [] => (0, 0)\n  | (a, b) :: t => addN (mulN a b) (dotN t)')
def pn(v): return '(%d, %d)' % ((v, 0) if v >= 0 else (0, -v))
L.append('def dN : List ((ℕ × ℕ) × (ℕ × ℕ)) := [' + ', '.join('(%s, %s)' % (pn(x), pn(y)) for x, y in zip(xs, ys)) + ']')
L.append('theorem tN : (dotN dN).1 + 7 ≠ (dotN dN).2 := by decide +kernel')
# F: Int fractions without normalisation (num, den) with den = 2^28
L.append('structure F where\n  n : ℤ\n  d : ℕ')
L.append('def F.mul (a b : F) : F := ⟨a.n * b.n, a.d * b.d⟩')
L.append('def F.add (a b : F) : F := ⟨a.n * b.d + b.n * a.d, a.d * b.d⟩')
L.append('def dotF : List (F × F) → F\n  | [] => ⟨0, 1⟩\n  | (a, b) :: t => F.add (F.mul a b) (dotF t)')
L.append('def dF : List (F × F) := [' + ', '.join('(⟨%d, 268435456⟩, ⟨%d, 268435456⟩)' % (x, y) for x, y in zip(xs, ys)) + ']')
L.append('theorem tF : (dotF dF).n ≠ 7 := by decide +kernel')
# Nat-only magnitudes (all positive) to see the floor
L.append('def dotP : List (ℕ × ℕ) → ℕ\n  | [] => 0\n  | (a, b) :: t => a * b + dotP t')
L.append('def dP : List (ℕ × ℕ) := [' + ', '.join('(%d, %d)' % (abs(x), abs(y)) for x, y in zip(xs, ys)) + ']')
L.append('theorem tP : dotP dP ≠ 7 := by decide +kernel')
L.append('end KernP3')
print('\n'.join(L))
