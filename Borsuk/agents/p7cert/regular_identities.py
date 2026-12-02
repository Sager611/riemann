"""Exact check (sympy) of the two polynomial identities behind Lemma REG (for the Lean proof).
Point identity, for a in R^4, sigma = sum a, j fixed, C_j = 3/5 - 2|a|^2 + (2/5) sigma^2 + (2/5) sigma - 2 a_j  (C_j >= 0 <=> |x - v_j| <= 1):
  2 (1 + sigma) (41/100 - Phi(a)) = (18/25)(sigma - 37/45)^2 + 52/5625 + 8 sum_k a_k (a_j - a_k) + 4 sigma C_j,
  Phi(a) = 4|a|^2 - sigma^2 + (sigma - 9/10)^2 / 5.
Pair identity, M = 2(I - J/5):
  Phi(a) + Phi(b) - (a-b)'M(a-b) = 2 |a + b - (sigma_a + sigma_b)/4 * 1|^2 + (sigma_a + sigma_b - 9/5)^2 / 10."""
import sympy as sp
a = sp.symbols('a1:5'); b = sp.symbols('b1:5')
R = sp.Rational
sa = sum(a); sb = sum(b)
n2 = lambda v: sum(t * t for t in v)
Phi = lambda v, s: 4 * n2(v) - s ** 2 + (s - R(9, 10)) ** 2 / 5
for j in range(4):
    Cj = R(3, 5) - 2 * n2(a) + R(2, 5) * sa ** 2 + R(2, 5) * sa - 2 * a[j]
    lhs = 2 * (1 + sa) * (R(41, 100) - Phi(a, sa))
    rhs = R(18, 25) * (sa - R(37, 45)) ** 2 + R(52, 5625) + 8 * sum(a[k] * (a[j] - a[k]) for k in range(4)) + 4 * sa * Cj
    assert sp.expand(lhs - rhs) == 0, j
M = 2 * (sp.eye(4) - sp.ones(4, 4) / 5)
d = sp.Matrix([a[i] - b[i] for i in range(4)])
pair = Phi(a, sa) + Phi(b, sb) - (d.T * M * d)[0]
rhs2 = 2 * sum((a[i] + b[i] - (sa + sb) / 4) ** 2 for i in range(4)) + (sa + sb - R(9, 5)) ** 2 / 10
assert sp.expand(pair - rhs2) == 0
print('both identities verified exactly (sympy)')
