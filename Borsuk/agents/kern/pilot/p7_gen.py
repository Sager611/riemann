#!/usr/bin/env python3
"""Pilot P7 (agent kern): per-op kernel cost, direct vs typeclass, Int vs Nat vs KQ (List.rec traversal)."""
import random
random.seed(3)
K = 1000
xs = [random.randint(-2 ** 28, 2 ** 28) for _ in range(K)]
ys = [random.randint(-2 ** 28, 2 ** 28) for _ in range(K)]
L = ['set_option Elab.async false', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP7']
def thm(name, stmt):
    L.append('#eval "MARK %s"' % name)
    L.append('theorem %s : %s := by decide +kernel' % (name, stmt))
def ilit(v): return '(%d : Int)' % v
L.append('def dI : List (Int × Int) := [' + ', '.join('(%s, %s)' % (ilit(x), ilit(y)) for x, y in zip(xs, ys)) + ']')
L.append('def dN : List (Nat × Nat) := [' + ', '.join('(%d, %d)' % (abs(x), abs(y)) for x, y in zip(xs, ys)) + ']')
L.append('noncomputable def cntI (l : List (Int × Int)) : Nat := List.rec 0 (fun _ _ ih => Nat.add ih 1) l')
L.append('noncomputable def dotIt (l : List (Int × Int)) : Int := List.rec 0 (fun ab _ ih => ab.1 * ab.2 + ih) l')
L.append('noncomputable def dotId (l : List (Int × Int)) : Int := List.rec 0 (fun ab _ ih => Int.add (Int.mul ab.1 ab.2) ih) l')
L.append('noncomputable def dotNt (l : List (Nat × Nat)) : Nat := List.rec 0 (fun ab _ ih => ab.1 * ab.2 + ih) l')
L.append('noncomputable def dotNd (l : List (Nat × Nat)) : Nat := List.rec 0 (fun ab _ ih => Nat.add (Nat.mul ab.1 ab.2) ih) l')
L.append('structure KQ where\n  n : Int\n  d : Nat')
L.append('def KQ.add (x y : KQ) : KQ := ⟨Int.add (Int.mul x.n (Int.ofNat y.d)) (Int.mul y.n (Int.ofNat x.d)), Nat.mul x.d y.d⟩')
L.append('def KQ.mul (x y : KQ) : KQ := ⟨Int.mul x.n y.n, Nat.mul x.d y.d⟩')
L.append('def dQ : List (KQ × KQ) := [' + ', '.join('(⟨%s, 268435456⟩, ⟨%s, 268435456⟩)' % (ilit(x), ilit(y)) for x, y in zip(xs, ys)) + ']')
L.append('noncomputable def dotQ (l : List (KQ × KQ)) : KQ := List.rec ⟨0, 1⟩ (fun ab _ ih => KQ.add (KQ.mul ab.1 ab.2) ih) l')
thm('cnt', 'Nat.beq (cntI dI) 7 = false')
thm('Itc', 'Int.decEq (dotIt dI) 7 = isFalse (by decide)' if False else '(dotIt dI == 7) = false')
thm('Idir', '(dotId dI == 7) = false')
thm('Ntc', 'Nat.beq (dotNt dN) 7 = false')
thm('Ndir', 'Nat.beq (dotNd dN) 7 = false')
thm('KQ', '((dotQ dQ).n == 7) = false')
L.append('#eval "MARK end"')
L.append('end KernP7')
print('\n'.join(L))
