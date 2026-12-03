"""gadget.py (agent t4dep): build and EXACTLY certify a parity-path counterexample to PLAIN SEP-1 (singleton separator, contact p_a anchored
to colour a) at threshold T: s (list {e1}) - y_1 - ... - y_k - s' (list {e2}), every y_i near-diametral to the three contacts outside {c1, c2}
(list within {c1, c2}), consecutive points near-diametral; e1, e2 in {c1, c2} with the parity making a 2-list path uncolourable.
Optimisation: SLSQP maximising the minimum slack; then the points are rounded to 2^-36 rationals and checked in exact arithmetic:
gadget points strictly inside the ball |x|^2 < r (so the contact set is exactly the five contacts), |x - p_a|^2 <= 1, all pairs <= 1,
exact lists L(x) = {a : |x - p_a|^2 < T^2}, exact near-diametral graph (>= T^2), and an exhaustive list-colouring search (contacts fixed).
ODD-CYCLE mode (E1 = -1): k (odd) points of type F3 forming a near-diametral k-cycle (no singleton lists needed).
Usage: gadget.py NAME TN TD C1 C2 K E1 E2 NSTART OUT.json   (4-D exact blockers, or 5-D ones given in H = {sum = 0})"""
import sys, os, json, itertools
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
NAME = sys.argv[1]; T = Fr(int(sys.argv[2]), int(sys.argv[3])); c1, c2, k, e1, e2 = map(int, sys.argv[4:9]); NST = int(sys.argv[9]); OUT = sys.argv[10]
B = next(b for b in blockers.load_all() if b['name'] == NAME); DIM = B['dim']
P = B['Xf'][:5]; r = B['rf']; Tf = float(T); R = np.sqrt(r); rng = np.random.default_rng(int(sys.argv[9]) * 7 + k)
F3 = [a for a in range(5) if a not in (c1, c2)]
if e1 < 0:                                         # ODD-CYCLE mode: k (odd) points of type F3 forming a near-diametral k-cycle
    npt = k; farc = [F3] * k; edges = [(i, (i + 1) % k) for i in range(k)]
else:
    npt = k + 2; farc = [[a for a in range(5) if a != e1]] + [F3] * k + [[a for a in range(5) if a != e2]]
    edges = [(i, i + 1) for i in range(npt - 1)]
def slack(z):
    X = z[:-1].reshape(npt, 4); t = z[-1]; out = [r * (1 - 1e-6) - (X ** 2).sum(1), (1 - ((X[:, None] - P[None]) ** 2).sum(2)).ravel()]
    for i in range(npt): out.append(np.array([((X[i] - P[a]) ** 2).sum() - Tf * Tf for a in farc[i]]))
    D2 = ((X[:, None] - X[None]) ** 2).sum(2); iu = np.triu_indices(npt, 1); out.append(1 - D2[iu])
    out.append(np.array([D2[i, j] - Tf * Tf for i, j in edges]))
    return np.concatenate(out) - t
best = None
for st in range(NST):
    if e1 < 0:                                     # start on a rotating-chord polygon in a random 2-plane, shifted away from F3
        u = -P[F3].mean(0); u /= np.linalg.norm(u); Q, _ = np.linalg.qr(np.c_[u, rng.normal(size=(4, 3))]); a1, a2 = Q[:, 1], Q[:, 2]
        th = np.pi * (k - 1) / k * np.arange(k); X0 = 0.3 * u + 0.5 * (np.cos(th)[:, None] * a1 + np.sin(th)[:, None] * a2) + 0.02 * rng.normal(size=(k, 4))
    else:
        X0 = rng.normal(size=(npt, 4)); X0 *= R * rng.uniform(0.85, 0.99) / np.linalg.norm(X0, axis=1, keepdims=True)
    z0 = np.r_[X0.ravel(), -0.5]
    res = minimize(lambda z: -z[-1], z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': slack}], options={'maxiter': 2000, 'ftol': 1e-12})
    if slack(res.x).min() > -1e-10 and (best is None or res.x[-1] > best[-1]): best = res.x
    if best is not None and best[-1] > 2e-5: break
if best is None or best[-1] <= 1e-9:
    print(json.dumps({'conf': NAME, 'T': str(T), 'k': k, 'ends': [e1, e2], 'lists2': [c1, c2], 'realised': False, 'best_slack': None if best is None else float(best[-1])})); sys.exit()
X = best[:-1].reshape(npt, 4)
# exact rounding and verification
Pex = [tuple(Fr(c) for c in p) for p in B['C']]; Rex = Fr(B['R']); S = 2 ** 36
if DIM == 4: G = [tuple(Fr(int(round(c * S)), S) for c in x) for x in X]
else:                                              # 5-D blockers: exact coordinates in H = {sum = 0} of Q^5; X = x5 @ BH
    G = []
    for x in X:
        g = [Fr(int(round(c * S)), S) for c in blockers.BH @ x]; m = sum(g) / 5; G.append(tuple(c - m for c in g))
O = tuple(Fr(0) for _ in range(DIM))
d2 = blockers.d2; T2 = T * T; ok = True; why = []
for g in G:
    if not d2(g, O) < Rex: ok = False; why.append('outside ball')
    if not all(d2(g, p) <= 1 for p in Pex): ok = False; why.append('contact distance > 1')
for g, h in itertools.combinations(G, 2):
    if not d2(g, h) <= 1: ok = False; why.append('pair > 1')
assert all(d2(p, q) <= 1 for p, q in itertools.combinations(Pex, 2)) and all(d2(p, O) == Rex for p in Pex)
Lst = [[a for a in range(5) if d2(g, Pex[a]) < T2] for g in G]
E = [(i, j) for i, j in itertools.combinations(range(npt), 2) if d2(G[i], G[j]) >= T2]
def colourable():
    for col in itertools.product(*Lst):
        if all(col[i] != col[j] for i, j in E): return True
    return False
col_ok = colourable()
rec = {'conf': NAME, 'r': str(Rex), 'T': str(T), 'k': k, 'ends': [e1, e2], 'lists2': [c1, c2], 'realised': True, 'slack': float(best[-1]),
       'exact_admissible': ok, 'why': sorted(set(why)), 'exact_lists': Lst, 'exact_far_edges': E, 'SEP1_colourable_exact': col_ok,
       'CERTIFIED_SEP1_COUNTEREXAMPLE': bool(ok and not col_ok)}
print(json.dumps({k_: v for k_, v in rec.items() if k_ not in ('exact_far_edges',)}))
if ok and not col_ok:
    json.dump({**rec, 'contacts': [[str(c) for c in p] for p in Pex], 'points': [[str(c) for c in g] for g in G]}, open(OUT, 'w'), indent=1)
