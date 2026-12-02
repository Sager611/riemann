#!/usr/bin/env python3
"""cex4: how much of TWO Σ-spheres (2-spheres of diameter 1 on the circumsphere, R^2 = 1/3, centred at directions c1, c2 at angle
DELTA) can coexist, and what E_1 do they carry?  Chords of Σ_i: y± = R(c_i/2 ± (sqrt3/2) e), e ⊥ c_i (exact distance 1).  Conflict
graph between chords of Σ_1 and Σ_2 (some endpoint pair > 1 apart); maximum compatible chord set = maximum independent set of the
bipartite conflict graph (König: N1 + N2 - max matching).  Optional equilateral contacts (chords conflicting with a contact are
dropped first; then c1 = -p^ and c2 is tilted by DELTA from c1 towards a random direction).  E_1 of the retained chords (plus
contact pairs) on Haar fans.  Usage: two_sigma.py DELTA_DEG NCHORD NFAN CONTACTS(0/1) SEED"""
import sys, numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
DEL, NCH, NF, WITHC, SEED = np.radians(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
if WITHC:
    c1 = -CT[0] / R; t = rng.normal(size=4); t -= (t @ c1) * c1; t /= np.linalg.norm(t)
else:
    c1 = np.array([1.0, 0, 0, 0]); t = np.array([0, 1.0, 0, 0])
c2 = np.cos(DEL) * c1 + np.sin(DEL) * t
def chords(c, n):
    E = rng.normal(size=(n, 4)); E -= (E @ c)[:, None] * c; E /= np.linalg.norm(E, axis=1, keepdims=True)
    return R * (0.5 * c + np.sqrt(3) / 2 * E), R * (0.5 * c - np.sqrt(3) / 2 * E)
def d2(P, Q): return np.maximum((P * P).sum(1)[:, None] + (Q * Q).sum(1)[None] - 2 * P @ Q.T, 0)
A1, B1 = chords(c1, NCH); A2, B2 = chords(c2, NCH)
if WITHC:
    ok1 = (d2(A1, CT) <= 1 + 1e-12).all(1) & (d2(B1, CT) <= 1 + 1e-12).all(1); ok2 = (d2(A2, CT) <= 1 + 1e-12).all(1) & (d2(B2, CT) <= 1 + 1e-12).all(1)
    A1, B1, A2, B2 = A1[ok1], B1[ok1], A2[ok2], B2[ok2]
n1, n2 = len(A1), len(A2)
conf = np.zeros((n1, n2), bool)
for P in (A1, B1):
    for Qm in (A2, B2): conf |= d2(P, Qm) > 1 + 1e-12
M = maximum_bipartite_matching(csr_matrix(conf.astype(np.int8)), perm_type='column'); m = int((M >= 0).sum())
# König: min vertex cover from the matching -> max independent set
match_l = M; match_r = -np.ones(n2, int); match_r[M[M >= 0]] = np.flatnonzero(M >= 0)
visL = np.zeros(n1, bool); visR = np.zeros(n2, bool); stack = list(np.flatnonzero(M < 0)); visL[stack] = True
adj = [np.flatnonzero(conf[i]) for i in range(n1)]
while stack:
    i = stack.pop()
    for j in adj[i]:
        if not visR[j]:
            visR[j] = True; k = match_r[j]
            if k >= 0 and not visL[k]: visL[k] = True; stack.append(k)
keep1 = visL; keep2 = ~visR            # independent set = (L visited) ∪ (R not visited)
assert not conf[np.ix_(keep1, keep2)].any()
X1a, X1b, X2a, X2b = A1[keep1], B1[keep1], A2[keep2], B2[keep2]
tot = tot1 = tot2 = 0
for f in range(NF):
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); U = V5 @ Q.T
    bad = set(); b1 = set(); b2 = set()
    for (Pa, Pb, S_) in ((X1a, X1b, b1), (X2a, X2b, b2)):
        if len(Pa):
            ca = np.argmax(Pa @ U.T, 1); cb = np.argmax(Pb @ U.T, 1); S_.update(ca[ca == cb].tolist())
    if WITHC:
        cc = np.argmax(CT @ U.T, 1)
        for i in range(3):
            for j in range(i + 1, 3):
                if cc[i] == cc[j]: bad.add(int(cc[i]))
    bad |= b1 | b2; tot += len(bad); tot1 += len(b1); tot2 += len(b2)
print('delta %.1f  contacts %d  chords %d + %d  max compatible %d + %d (matching %d)  E_1(both) %.4f  E(Σ1 part) %.4f  E(Σ2 part) %.4f  +- %.4f' % (np.degrees(DEL), WITHC, n1, n2, keep1.sum(), keep2.sum(), m, tot / NF, tot1 / NF, tot2 / NF, np.sqrt(tot / NF / NF)))
