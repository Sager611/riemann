#!/usr/bin/env python3
"""Pilot P5 (agent kern): baseline kernel step costs."""
L = ['set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP5']
L.append('def cnt (l : List Nat) : Nat := List.rec 0 (fun _ _ ih => ih + 1) l')
L.append('def natLoop (n : Nat) : Nat := Nat.rec 0 (fun _ ih => ih + 1) n')
for K in (1000, 4000):
    L.append('def z%d : List Nat := [%s]' % (K, ', '.join(['0'] * K)))
    L.append('def r%d : List Nat := [%s]' % (K, ', '.join(str(i * 7919 % 1000003) for i in range(K))))
    L.append('theorem tz%d : cnt z%d ≠ 7 := by decide +kernel' % (K, K))
    L.append('theorem tr%d : cnt r%d ≠ 7 := by decide +kernel' % (K, K))
    L.append('theorem tn%d : natLoop %d ≠ 7 := by decide +kernel' % (K, K))
    L.append('theorem tl%d : z%d.length ≠ 7 := by decide +kernel' % (K, K))
# manual cons chain without list literal sugar
L.append('def m1000 : List Nat := ' + ''.join('List.cons 0 (' for _ in range(1000)) + 'List.nil' + ')' * 1000)
L.append('theorem tm1000 : cnt m1000 ≠ 7 := by decide +kernel')
L.append('end KernP5')
print('\n'.join(L))
