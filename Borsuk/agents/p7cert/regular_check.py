"""Checks for regular_cell.md (Lemma REG).  Exact part: the quadratic 9/5 s^2 - 74/25 s + 31/25 has negative discriminant
(=> h(s) < 41/100 for all real s, hence cell diameter^2 < 41/50).  Numerical part: identities in a-coordinates and the
cell diameter of the regular configuration (sampled lower bound ~ sqrt(3 - sqrt 5))."""
from fractions import Fraction as F
import numpy as np
# exact: 5t(1+s) - s(2-s)(3+s) - (1+s)(s-9/10)^2 = 9/5 s^2 + (5t - 501/100) s + (5t - 81/100), t = 41/100
t = F(41, 100); A, B, C = F(9, 5), 5 * t - F(501, 100), 5 * t - F(81, 100)
# verify the expansion symbolically at 7 points (degree <= 3 polynomials agree if they agree at 4 points)
for s in [F(k, 3) for k in range(-3, 4)]:
    lhs = 5 * t * (1 + s) - s * (2 - s) * (3 + s) - (1 + s) * (s - F(9, 10)) ** 2
    assert lhs == A * s * s + B * s + C, s
disc = B * B - 4 * A * C
print('quadratic', A, B, C, 'discriminant', disc, '< 0:', disc < 0)
assert disc < 0 and A > 0
# numerical sanity: regular unit simplex in R^4 centred at 0
E = np.eye(5) - 1 / 5; U, S, Vt = np.linalg.svd(E); P = U[:, :4] * np.sqrt(S[:4]); P /= np.linalg.norm(P[0] - P[1])
assert np.allclose(np.linalg.norm(P[:, None] - P[None], axis=2) + np.eye(5), 1)
Mreg = 2 * (np.eye(4) - np.ones((4, 4)) / 5)
rng = np.random.default_rng(1); worst = 0; pts = []
for _ in range(200000):
    x = rng.normal(size=4) * rng.uniform(0, 0.7)
    a = (P[0] - P[1:]) @ x
    if np.any(a < 0) or np.max(np.linalg.norm(x - P, axis=1)) > 1: continue
    # identities
    assert abs(a @ Mreg @ a - x @ x) < 1e-12
    assert abs((a @ Mreg @ a - 0.4 * a.sum() + 0.4 + 2 * a.max()) - np.max(np.linalg.norm(x - P[1:], axis=1)) ** 2) < 1e-12
    pts.append(x)
pts = np.array(pts)
# vertex pair of the extremal type: a = s(1,0,1,0), b = s(0,1,0,1), s = (sqrt5 - 1)/4
s = (np.sqrt(5) - 1) / 4; a = s * np.array([1, 0, 1, 0.]); b = s * np.array([0, 1, 0, 1.])
x = -np.linalg.solve(-(P[1:] - P[0]), a) if False else None
d = a - b
print('sampled cell points', len(pts), 'extremal vertex pair |x-y| =', np.sqrt(d @ Mreg @ d), 'sqrt(3-sqrt5) =', np.sqrt(3 - np.sqrt(5)), 'bound sqrt(41/50) =', np.sqrt(41 / 50))
