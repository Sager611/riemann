"""Central-cone lemma (n = 4), exact checks.
u_0..u_4: unit vectors, <u_i,u_j> = -1/4 (i != j) (regular simplex inscribed in the unit sphere, centre 0).
Cone C_0 = {x : <x,u_j> <= <x,u_0> for all j}.  f_k = -u_{k+1} (k = 0..3), Gram 1 / -1/4; x = sum a_k f_k.
Claims: <x, u_0 - u_{j+1}> = 5/4 a_j  (so x in C_0 iff a >= 0);  |x|^2 = 5/4 |a|^2 - A^2/4;
|x - y|^2 <= 5/3 (|x|^2 + |y|^2) for a, b >= 0, with
5/3(|x|^2+|y|^2) - |x-y|^2 = 5/6 sum_k (a_k + b_k - (A+B)/4)^2 + (A-B)^2/24 + 5/6 sum_k a_k b_k.
Explicit simplex: u_0 = -(1/2)(1,1,1,1), u_k = (sqrt5/2) e_k + ((1 - sqrt5)/8)(1,1,1,1)."""
import sympy as sp
a = sp.symbols('a0:4'); b = sp.symbols('b0:4')
A = sum(a); B = sum(b)
G = sp.Matrix(4, 4, lambda i, j: 1 if i == j else -sp.Rational(1, 4))
nrm = lambda v: sp.expand((sp.Matrix(v).T * G * sp.Matrix(v))[0])
assert sp.expand(nrm(a) - (sp.Rational(5, 4) * sum(x**2 for x in a) - A**2 / 4)) == 0
# <x, u_0> = sum a_k <-u_{k+1}, u_0> = A/4 ; <x, u_{j+1}> = -(G a)_j
for j in range(4):
    lhs = A / 4 + (G * sp.Matrix(a))[j]
    assert sp.expand(lhs - sp.Rational(5, 4) * a[j]) == 0
d = [a[k] - b[k] for k in range(4)]
D = sp.expand(sp.Rational(5, 3) * (nrm(a) + nrm(b)) - nrm(d))
cert = sp.expand(sp.Rational(5, 6) * sum((a[k] + b[k] - (A + B) / 4)**2 for k in range(4)) + (A - B)**2 / 24 + sp.Rational(5, 6) * sum(a[k] * b[k] for k in range(4)))
assert sp.expand(D - cert) == 0
print('cone certificate identity OK')
# tight pair: a = (1,1,0,0), b = (0,0,1,1): |x|^2 = |y|^2 = 3/2, |x-y|^2 = 5 = 10/3 * 3/2
sub = dict(zip(a, [1, 1, 0, 0])); sub.update(dict(zip(b, [0, 0, 1, 1])))
print('tight pair: |x|^2 =', nrm([1, 1, 0, 0]), ' |x-y|^2 =', nrm([1, 1, -1, -1]), ' ratio', nrm([1, 1, -1, -1]) / nrm([1, 1, 0, 0]))
s5 = sp.sqrt(5); bb = (1 - s5) / 8
U = [sp.Matrix([-sp.Rational(1, 2)] * 4)] + [sp.Matrix([s5 / 2 * (1 if i == k else 0) + bb for i in range(4)]) for k in range(4)]
for i in range(5):
    for j in range(5):
        v = sp.simplify((U[i].T * U[j])[0])
        assert v == (1 if i == j else -sp.Rational(1, 4)), (i, j, v)
print('explicit regular simplex Gram OK')

