#!/usr/bin/env python3
"""Pilot P9 (agent kern): straight-line polynomial cost for signed representations (Int vs Nat pairs vs sign-mag)."""
import random
random.seed(5)
N = 200
L = ['set_option Elab.async false', 'set_option maxRecDepth 100000', 'set_option profiler true',
     'set_option profiler.threshold 1', 'namespace KernP9']
def thm(name, stmt):
    L.append('#eval "MARK %s"' % name)
    L.append('theorem %s : %s := by decide +kernel' % (name, stmt))
# polynomial: q(x) = sum_{j,k} M_jk x_j x_k with fixed M (4x4), plus linear terms; x from data
M = [[random.randint(-2**20, 2**20) for _ in range(4)] for _ in range(4)]
xs = [[random.randint(-2**28, 2**28) for _ in range(4)] for _ in range(N)]
# Int version
def ipoly(mul, add, var):
    terms = []
    for j in range(4):
        inner = None
        for k in range(4):
            t = mul('(%d : Int)' % M[j][k], var(k))
            inner = t if inner is None else add(inner, t)
        terms.append(mul(var(j), inner))
    e = terms[0]
    for t in terms[1:]: e = add(e, t)
    return e
L.append('structure V4 where\n  x0 : Int\n  x1 : Int\n  x2 : Int\n  x3 : Int')
L.append('def qI (v : V4) : Int := ' + ipoly(lambda a, b: '(%s * %s)' % (a, b), lambda a, b: '(%s + %s)' % (a, b), lambda k: 'v.x%d' % k))
L.append('def qId (v : V4) : Int := ' + ipoly(lambda a, b: '(Int.mul %s %s)' % (a, b), lambda a, b: '(Int.add %s %s)' % (a, b), lambda k: 'v.x%d' % k))
L.append('def dI : List V4 := [' + ', '.join('⟨%s⟩' % ', '.join('(%d : Int)' % c for c in x) for x in xs) + ']')
L.append('noncomputable def sumI (f : V4 → Int) (l : List V4) : Nat := List.rec 0 (fun v _ ih => Nat.add ih (if f v < 0 then 1 else 0)) l')
# pair version: Z = (p, n)
L.append('structure Z where\n  p : Nat\n  n : Nat')
L.append('def Z.add (a b : Z) : Z := ⟨Nat.add a.p b.p, Nat.add a.n b.n⟩')
L.append('def Z.mul (a b : Z) : Z := ⟨Nat.add (Nat.mul a.p b.p) (Nat.mul a.n b.n), Nat.add (Nat.mul a.p b.n) (Nat.mul a.n b.p)⟩')
L.append('def Z.neg' + ' (a : Z) : Z := ⟨a.n, a.p⟩')
L.append('def Z.ltz (a : Z) : Bool := Nat.blt a.p a.n')
def zc(c): return '(⟨%d, %d⟩ : Z)' % ((c, 0) if c >= 0 else (0, -c))
def zpoly(var):
    terms = []
    for j in range(4):
        inner = None
        for k in range(4):
            t = '(Z.mul %s %s)' % (zc(M[j][k]), var(k))
            inner = t if inner is None else '(Z.add %s %s)' % (inner, t)
        terms.append('(Z.mul %s %s)' % (var(j), inner))
    e = terms[0]
    for t in terms[1:]: e = '(Z.add %s %s)' % (e, t)
    return e
L.append('structure W4 where\n  x0 : Z\n  x1 : Z\n  x2 : Z\n  x3 : Z')
L.append('def qZ (v : W4) : Z := ' + zpoly(lambda k: 'v.x%d' % k))
L.append('def dZ : List W4 := [' + ', '.join('⟨%s⟩' % ', '.join(zc(c) for c in x) for x in xs) + ']')
L.append('noncomputable def sumZ (l : List W4) : Nat := List.rec 0 (fun v _ ih => Nat.add ih (if Z.ltz (qZ v) then 1 else 0)) l')
# sign-magnitude: S = (s : Bool, m : Nat)
L.append('structure S where\n  s : Bool\n  m : Nat')
L.append('def S.mul (a b : S) : S := ⟨xor a.s b.s, Nat.mul a.m b.m⟩')
L.append('def S.add (a b : S) : S := cond (a.s == b.s) ⟨a.s, Nat.add a.m b.m⟩ (cond (Nat.ble b.m a.m) ⟨a.s, Nat.sub a.m b.m⟩ ⟨b.s, Nat.sub b.m a.m⟩)')
L.append('def S.ltz (a : S) : Bool := a.s && Nat.blt 0 a.m')
def sc(c): return '(⟨%s, %d⟩ : S)' % ('true' if c < 0 else 'false', abs(c))
def spoly(var):
    terms = []
    for j in range(4):
        inner = None
        for k in range(4):
            t = '(S.mul %s %s)' % (sc(M[j][k]), var(k))
            inner = t if inner is None else '(S.add %s %s)' % (inner, t)
        terms.append('(S.mul %s %s)' % (var(j), inner))
    e = terms[0]
    for t in terms[1:]: e = '(S.add %s %s)' % (e, t)
    return e
L.append('structure X4 where\n  x0 : S\n  x1 : S\n  x2 : S\n  x3 : S')
L.append('def qS (v : X4) : S := ' + spoly(lambda k: 'v.x%d' % k))
L.append('def dS : List X4 := [' + ', '.join('⟨%s⟩' % ', '.join(sc(c) for c in x) for x in xs) + ']')
L.append('noncomputable def sumS (l : List X4) : Nat := List.rec 0 (fun v _ ih => Nat.add ih (if S.ltz (qS v) then 1 else 0)) l')
# expected count
def q(x): return sum(x[j] * M[j][k] * x[k] for j in range(4) for k in range(4))
cnt = sum(1 for x in xs if q(x) < 0)
thm('Itc', 'Nat.beq (sumI qI dI) %d = true' % cnt)
thm('Idir', 'Nat.beq (sumI qId dI) %d = true' % cnt)
thm('Zpair', 'Nat.beq (sumZ dZ) %d = true' % cnt)
thm('Smag', 'Nat.beq (sumS dS) %d = true' % cnt)
L.append('#eval "MARK end"')
L.append('end KernP9')
print('\n'.join(L))
