#!/usr/bin/env python3
"""Pilot P13 (agent kern): kernel cost of String splitting and token parsing (DR cover format)."""
import random
random.seed(7)
L = ['set_option Elab.async false', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP13']
L.append('def toks (s : String) : List String := (s.splitOn " ").filter (· ≠ "")')
for n in (200, 2000):
    toks = ' '.join(str(random.randint(-10**11, 10**11)) for _ in range(n))
    L.append('def s%d : String := "%s"' % (n, toks))
    L.append('#eval "MARK len%d"' % n)
    L.append('theorem len%d : (toks s%d).length = %d := by decide +kernel' % (n, n, n))
    tot = sum(int(t) for t in toks.split())
    L.append('#eval "MARK sum%d"' % n)
    L.append('theorem sum%d : ((toks s%d).map (fun t => t.toInt?.getD 0)).sum = %d := by decide +kernel' % (n, n, tot))
L.append('#eval "MARK end"')
L.append('end KernP13')
print('\n'.join(L))
