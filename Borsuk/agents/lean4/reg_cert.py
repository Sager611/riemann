"""Lemma REG in c-coordinates: x - v0 = sum_k c_k e_k, e_k = v_k - v0, Gram(e) = 1 on diagonal, 1/2 off it.
Exact (sympy) checks of the two polynomial identities used in the Lean proof, plus a numerical falsification run."""
import sympy as sp
import numpy as np
c = sp.symbols('c1:5'); d = sp.symbols('d1:5')
C = sum(c); D = sum(d)
G = sp.Matrix(4, 4, lambda i, j: 1 if i == j else sp.Rational(1, 2))
cv = sp.Matrix(c); dv = sp.Matrix(d)
q = sp.expand((cv.T * G * cv)[0])                       # |x - v0|^2
s = [sp.expand((G * cv)[j]) for j in range(4)]          # <x - v0, e_j>
assert sp.expand(q - (sum(ci**2 for ci in c) + C**2) / 2) == 0
assert all(sp.expand(s[j] - (c[j] + C) / 2) == 0 for j in range(4))
# distances: |x - v_j|^2 = q - 2 s_j + 1
a = [sp.Rational(1, 2) - s[j] for j in range(4)]        # paper's a_j (cell: a_j >= 0)
sig = sp.expand(sum(a))
assert sp.expand(sig - (2 - sp.Rational(5, 2) * C)) == 0
Phi = lambda cc: sum(x**2 for x in cc) - sum(cc)**2 / 4 + sp.Rational(5, 4) * (sum(cc) - sp.Rational(11, 25))**2
pi2 = sp.expand(sum(x**2 for x in a) - sig**2 / 4)
assert sp.expand(4 * pi2 + (sig - sp.Rational(9, 10))**2 / 5 - Phi(c)) == 0
# identity 1: Phi(c) + Phi(d) - |x - y|^2 = 1/2 sum_j (w_j - W/4)^2 + 5/8 (W - 22/25)^2, w = c + d
Q = lambda v: sp.expand((sp.Matrix(v).T * G * sp.Matrix(v))[0])
w = [c[j] + d[j] for j in range(4)]; W = sum(w)
lhs1 = sp.expand(Phi(c) + Phi(d) - Q([c[j] - d[j] for j in range(4)]))
rhs1 = sp.expand(sp.Rational(1, 2) * sum((wj - W / 4)**2 for wj in w) + sp.Rational(5, 8) * (W - sp.Rational(22, 25))**2)
assert sp.expand(lhs1 - rhs1) == 0
print('identity 1 (sum of squares) OK')
# identity 2 (per point, argmax a = a_1, i.e. argmin c = c_1):
# (1 + sig)(41/100 - Phi) = P(sig)/5 + 2 sig B1 + 4 sum_j a_j (a_1 - a_j),  B1 = 2 s_1 - q >= 0 (ball at v_1)
P = sp.Rational(9, 5) * sig**2 - sp.Rational(74, 25) * sig + sp.Rational(31, 25)
B1 = 2 * s[0] - q
lhs2 = sp.expand((1 + sig) * (sp.Rational(41, 100) - Phi(c)))
rhs2 = sp.expand(P / 5 + 2 * sig * B1 + 4 * sum(a[j] * (a[0] - a[j]) for j in range(4)))
assert sp.expand(lhs2 - rhs2) == 0
print('identity 2 (per-point certificate) OK')
x = sp.symbols('x')
Pq = sp.Rational(9, 5) * x**2 - sp.Rational(74, 25) * x + sp.Rational(31, 25)
assert sp.expand(Pq - (sp.Rational(9, 5) * (x - sp.Rational(37, 45))**2 + sp.Rational(26, 1125))) == 0
print('P(x) = 9/5 (x - 37/45)^2 + 26/1125 > 0 OK')
print('a_1 - a_j =', [sp.simplify(a[0] - a[j]) for j in range(4)])
print('a_j =', a)
print('B1 =', sp.factor(B1))
# numerical falsification: max |x - y|^2 over cell ∩ balls, and max Phi over the cell ∩ balls
rng = np.random.default_rng(7)
Gn = np.array(G, dtype=float)
def feas(cc):
    qq = cc @ Gn @ cc; ss = Gn @ cc
    return np.all(ss <= 0.5 + 1e-15) and np.all(qq <= 2 * ss + 1e-15) and qq <= 1 + 1e-15
pts = []
for _ in range(400000):
    cc = rng.uniform(-1.2, 1.2, 4)
    if feas(cc): pts.append(cc)
pts = np.array(pts)
print('feasible samples', len(pts))
phis = np.array([np.sum(p**2) - p.sum()**2 / 4 + 1.25 * (p.sum() - 0.44)**2 for p in pts])
print('max Phi sampled', phis.max(), '(bound 0.41)')
D2 = ((pts[:, None, :] - pts[None, :, :]) @ Gn * (pts[:, None, :] - pts[None, :, :])).sum(-1) if len(pts) < 3000 else None
idx = rng.choice(len(pts), size=min(2500, len(pts)), replace=False); sub = pts[idx]
diff = sub[:, None, :] - sub[None, :, :]
D2 = np.einsum('ijk,kl,ijl->ij', diff, Gn, diff)
print('max |x-y|^2 sampled', D2.max(), '(true 3-sqrt5 =', 3 - np.sqrt(5), ', bound 41/50 = 0.82)')

