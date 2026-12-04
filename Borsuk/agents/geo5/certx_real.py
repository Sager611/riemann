"""certx_real.py (agent geo5): EXACT realisation in R^4 of a list-colour obstruction at a threshold T (SEP-1c failure certificate).
Re-optimises a numerical realisation (realise.py output) at T with margins MU on every non-far constraint (contacts pairwise in
[1/2 + MU, 1 - MU], points |x|^2 <= r - MU, all distances <= 1 - MU, weights >= 0.005) maximising the far slack, then rounds:
contacts = rho * u_a with u_a exact rational unit vectors (inverse stereographic projection), rho rational; points rational (2^-32).
Writes certs/real_<NAME>.json for real_verify.py.  Usage: certx_real.py RESULTFILE T_TARGET_SLACK_INDEX(best_t value) T_NUM T_DEN NAME [MU]"""
import sys, json
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
sys.path.insert(0, '.')
from realise import unpack

fn, tsel, TN, TD, NAME = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
MU = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-4
SIGMIN = float(sys.argv[7]) if len(sys.argv) > 7 else 0.02
LMINC = float(sys.argv[8]) if len(sys.argv) > 8 else 0.005
R = [json.loads(l) for l in open(fn)]
rec = [r for r in R if r.get('best_t') is not None and abs(r['best_t'] - tsel) < 1e-5][0]
k = rec['k']; E = rec['edges']; F = rec['F']; T = TN / TD; T2 = T * T
iu = [(a, b) for a in range(5) for b in range(a + 1, 5)]


def ineq(z):
    P, lam, r, X, t = unpack(z, k); out = []
    for a, b in iu:
        d = ((P[a] - P[b]) ** 2).sum(); out += [(1 - MU) ** 2 - d, d - (0.5 + MU) ** 2]
    out += list(r - MU - (X ** 2).sum(1))
    D = ((X[:, None] - X[None]) ** 2).sum(2)
    for i in range(k):
        for j in range(i + 1, k): out.append((1 - MU) ** 2 - D[i, j])
    DP = ((X[:, None] - P[None]) ** 2).sum(2); out += list(((1 - MU) ** 2 - DP).ravel())
    for i, j in E: out.append(D[i, j] - T2 - t)
    for i in range(k):
        for a in F[i]: out.append(DP[i, a] - T2 - t)
    out += list(lam - LMINC); out += [r - 0.3043, 0.3744 - r]
    Mc = np.vstack([P.T, np.ones(5)])
    out.append(np.linalg.svd(Mc, compute_uv=False).min() - SIGMIN)   # non-degenerate contacts: lam(P) well conditioned
    try: out += list(np.linalg.solve(Mc, np.r_[0, 0, 0, 0, 1.0]) - LMINC)
    except np.linalg.LinAlgError: out += [-1.0] * 5
    return np.array(out)


def eq(z):
    P, lam, r, X, t = unpack(z, k); return np.concatenate([(P ** 2).sum(1) - r, lam @ P, [lam.sum() - 1]])


z = np.array(rec['z']); z[-1] = -0.05
SIGT = SIGMIN
for SIGMIN in [s for s in (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05) if s <= SIGT] or [SIGT]:
    res = minimize(lambda z: -z[-1], z, jac=lambda z: np.r_[np.zeros(len(z) - 1), -1.0], method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': ineq}, {'type': 'eq', 'fun': eq}], options={'maxiter': 3000, 'ftol': 1e-14})
    z = res.x; print('  sigma_min >= %g: slack %.6f (min ineq %.1e)' % (SIGMIN, z[-1], ineq(z).min()), flush=True)
P, lam, r, X, t = unpack(z, k)
print('re-optimised slack t = %.6f at T = %s (min ineq %.2e, max |eq| %.2e), r = %.6f, lam = %s' % (t, '%d/%d' % (TN, TD), ineq(z).min(), np.abs(eq(z)).max(), r, np.round(lam, 4)))
assert t > 1e-6


def rat_unit(v, den=2 ** 44):
    v = v / np.linalg.norm(v); flip = v[-1] < 0
    if flip: v = -v
    s = [Fr(int(round(v[i] / (1 + v[-1]) * den)), den) for i in range(3)]
    q = sum(x * x for x in s); u = [2 * x / (1 + q) for x in s] + [(1 - q) / (1 + q)]
    return [-x for x in u] if flip else u


rho = Fr(int(round(np.sqrt(r) * 2 ** 44)), 2 ** 44)
C = [[rho * x for x in rat_unit(P[a])] for a in range(5)]
Y = [[Fr(int(round(X[i, j] * 2 ** 44)), 2 ** 44) for j in range(4)] for i in range(k)]
json.dump({'name': NAME, 'T': '%d/%d' % (TN, TD), 'r': str(rho * rho), 'edges': E, 'F': F, 'contacts': [[str(x) for x in c] for c in C],
           'points': [[str(x) for x in p] for p in Y], 'clusters': 'five singleton clusters (all contact distances >= 1/2)'},
          open('certs/real_%s.json' % NAME, 'w'), indent=0)
print('written certs/real_%s.json' % NAME)

