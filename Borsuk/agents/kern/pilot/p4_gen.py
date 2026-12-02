#!/usr/bin/env python3
"""Pilot P4 (agent kern): traversal overhead (brecOn vs List.rec) and linearity."""
import random, sys
random.seed(2)
L = ['import Mathlib.Data.Rat.Floor', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP4']
def data(K):
    xs = [random.randint(0, 2 ** 28) for _ in range(K)]
    ys = [random.randint(0, 2 ** 28) for _ in range(K)]
    return '[' + ', '.join('(%d, %d)' % (x, y) for x, y in zip(xs, ys)) + ']'
L.append('def dotP : List (ℕ × ℕ) → ℕ\n  | [] => 0\n  | (a, b) :: t => a * b + dotP t')
L.append('def dotQ (l : List (ℕ × ℕ)) : ℕ := List.rec 0 (fun ab _ ih => ab.1 * ab.2 + ih) l')
L.append('def cntQ (l : List (ℕ × ℕ)) : ℕ := List.rec 0 (fun _ _ ih => ih + 1) l')
for K in (500, 1000, 2000):
    L.append('def d%d : List (ℕ × ℕ) := %s' % (K, data(K)))
    L.append('theorem tP%d : dotP d%d ≠ 7 := by decide +kernel' % (K, K))
    L.append('theorem tQ%d : dotQ d%d ≠ 7 := by decide +kernel' % (K, K))
    L.append('theorem tC%d : cntQ d%d ≠ 7 := by decide +kernel' % (K, K))
L.append('end KernP4')
print('\n'.join(L))
