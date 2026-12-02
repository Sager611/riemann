import sympy as sp
a = sp.symbols('a1:5'); b = sp.symbols('b1:5')
A = sp.Matrix(a); B = sp.Matrix(b); one = sp.ones(4, 1)
sa = sum(a); sb = sum(b)
M = 2 * (sp.eye(4) - sp.ones(4, 4) / 5)
Phi = lambda v, s: 4 * (v.T * v)[0] - s**2 + (s - sp.Rational(9, 10))**2 / 5
ok = True
for j in range(4):
    Cj = sp.Rational(3, 5) - 2 * (A.T * A)[0] + sp.Rational(2, 5) * sa**2 + sp.Rational(2, 5) * sa - 2 * a[j]
    lhs = 2 * (1 + sa) * (sp.Rational(41, 100) - Phi(A, sa))
    rhs = sp.Rational(18, 25) * (sa - sp.Rational(37, 45))**2 + sp.Rational(52, 5625) + 8 * sum(a[k] * (a[j] - a[k]) for k in range(4)) + 4 * sa * Cj
    ok &= sp.expand(lhs - rhs) == 0
D = A - B
pair_lhs = Phi(A, sa) + Phi(B, sb) - (D.T * M * D)[0]
v = A + B - (sa + sb) / 4 * one
pair_rhs = 2 * (v.T * v)[0] + (sa + sb - sp.Rational(9, 5))**2 / 10
print('point identity all j:', ok, ' pair identity:', sp.expand(pair_lhs - pair_rhs) == 0)
# G2: |x - v1|^2 = 2|a|^2 - (2/5) s^2 - (2/5) s + 2/5 with a_j = 1/2 - (G c)_j, G = (I + J)/2
c = sp.Matrix(sp.symbols('c1:5')); G = (sp.eye(4) + sp.ones(4, 4)) / 2
av = sp.Matrix([sp.Rational(1, 2) - (G * c)[j] for j in range(4)]); s = sum(av)
print('G2:', sp.expand((c.T * G * c)[0] - (2 * (av.T * av)[0] - sp.Rational(2, 5) * s**2 - sp.Rational(2, 5) * s + sp.Rational(2, 5))) == 0)
print('G3 (M = G^-1):', sp.simplify(G.inv() - M) == sp.zeros(4, 4))
