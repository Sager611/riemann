#!/usr/bin/env python3
"""Pilot P6 (agent kern): kernel loop scaling, core only, labelled with markers."""
L = ['set_option Elab.async false', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP6']
L.append('def natLoop (n : Nat) : Nat := Nat.rec 0 (fun _ ih => ih + 1) n')
L.append('def natLoop2 (n : Nat) : Nat := Nat.rec 1 (fun _ ih => ih * 3 % 1000003) n')
L.append('def natLoop3 (n : Nat) : Nat := Nat.rec 1 (fun _ ih => (ih * 3) &&& 1048575) n')
L.append('def natLoopS : Nat → Nat\n  | 0 => 0\n  | n + 1 => natLoopS n + 1')
L.append('noncomputable def cnt (l : List Nat) : Nat := List.rec 0 (fun _ _ ih => ih + 1) l')
L.append('def cntS : List Nat → Nat\n  | [] => 0\n  | _ :: t => cntS t + 1')
def thm(name, stmt):
    L.append('#eval "MARK %s"' % name)
    L.append('theorem %s : %s := by decide +kernel' % (name, stmt))
for K in (1000, 4000):
    thm('tn%d' % K, 'natLoop %d ≠ 7' % K)
    thm('tm%d' % K, 'natLoop2 %d ≠ 7' % K)
    thm('tb%d' % K, 'natLoop3 %d ≠ 7' % K)
    thm('ts%d' % K, 'natLoopS %d ≠ 7' % K)
    L.append('def z%d : List Nat := [%s]' % (K, ', '.join(['0'] * K)))
    thm('tz%d' % K, 'cnt z%d ≠ 7' % K)
    thm('tzs%d' % K, 'cntS z%d ≠ 7' % K)
    thm('tl%d' % K, 'z%d.length ≠ 7' % K)
L.append('#eval "MARK end"')
L.append('end KernP6')
print('\n'.join(L))
