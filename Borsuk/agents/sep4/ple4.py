"""ple4.py (agent sep4): numerical exploration of PLE4 = four-contact patch list extension.
Rule PLE4(beta): slab S = {x in Omega4 : |t| <= beta} (t along N) FROZEN by nearest contact (colours 0..3); polar caps
P+ = {t > beta}, P- = {t < -beta}.  Colour P+ entirely with the free colour 4; colour each y in P- with an anchored colour a such that
no frozen point of cell a in X is at distance >= T from y.
Sufficient conditions (all finite-dimensional):
 C1(beta): no two points of one slab cell at distance in [T, 1]           -> report max admissible same-cell distance (want < T)
 C2(beta): beta > beta0 = sqrt(r - T^2/4) (caps independent)              -> exact
 C3(beta): no admissible {y in P-, z_0..z_3 in S, z_a in cell a} with |y - z_a| >= T for all a
           -> report max over such configurations of min_a |y - z_a| (want < T), all pairwise distances <= 1, all in Omega4.
Usage: ple4.py T BETA CONF.json ...   (numerical; SLSQP multi-start)"""
import sys, json, os
import numpy as np
from scipy.optimize import minimize
T = float(sys.argv[1]); BETA = float(sys.argv[2]); rng = np.random.default_rng(9)


def setup(f):
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r'])
    N = np.linalg.svd(P)[2][3]
    return P, r, N


def omega(x, P, r):
    return np.r_[r - x @ x, 1 - ((x - P) ** 2).sum(1)]


def cellc(x, P, a):
    return np.array([x @ P[a] - x @ P[b] for b in range(4) if b != a])


for f in sys.argv[3:]:
    P, r, N = setup(f); beta0 = np.sqrt(max(r - T * T / 4, 0))
    # C1
    c1 = 0.0
    for a in range(4):
        def cons(w):
            x, y = w[:4], w[4:]
            return np.r_[omega(x, P, r), omega(y, P, r), 1 - (x - y) @ (x - y), BETA - abs(x @ N), BETA - abs(y @ N), cellc(x, P, a), cellc(y, P, a)]
        for s in range(25):
            res = minimize(lambda w: -((w[:4] - w[4:]) ** 2).sum(), rng.normal(size=8) * 0.3, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 600, 'ftol': 1e-12})
            if cons(res.x).min() >= -1e-9:
                c1 = max(c1, float(np.sqrt(((res.x[:4] - res.x[4:]) ** 2).sum())))
    # C3: maximise s subject to |y - z_a|^2 >= s for all a (variables y, z_0..z_3, s)
    c3 = 0.0; wit = None
    def cons3(w):
        y = w[:4]; Z = w[4:20].reshape(4, 4); s = w[20]
        out = [omega(y, P, r), [-BETA - y @ N]]
        for a in range(4):
            out += [omega(Z[a], P, r), [BETA - abs(Z[a] @ N)], cellc(Z[a], P, a), [((y - Z[a]) ** 2).sum() - s, 1 - ((y - Z[a]) ** 2).sum()]]
            for b in range(a):
                out.append([1 - ((Z[a] - Z[b]) ** 2).sum()])
        return np.concatenate([np.atleast_1d(np.array(o, float)) for o in out])
    for s in range(60):
        w0 = np.r_[rng.normal(size=20) * 0.3, 0.5]
        res = minimize(lambda w: -w[20], w0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons3}], options={'maxiter': 1000, 'ftol': 1e-12})
        if cons3(res.x).min() >= -1e-8 and res.x[20] > c3:
            c3 = float(res.x[20]); wit = res.x
    print(json.dumps({'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'T': T, 'beta': BETA, 'beta0': round(beta0, 4), 'C2': bool(BETA > beta0),
                      'C1_max_same_cell': round(c1, 4), 'C1': bool(c1 < T), 'C3_max_min_dist': round(float(np.sqrt(max(c3, 0))), 4), 'C3': bool(np.sqrt(max(c3, 0)) < T)}), flush=True)
