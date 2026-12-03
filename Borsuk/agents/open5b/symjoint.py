"""symjoint.py — joint search (S3 x S2-symmetric configuration + KKM blocker of the aligned frame U): maximise r at T = 1, d >= dmin.
Configuration theta = (a', b', c', d') (coefficients of the unnormalised e, w_k, s in H; see symconf.py), P = L theta (linear), frame U
(= the (+,+) equivariant frame = Procrustes frame, since M = A is symmetric PD when b', d', a' - c' > 0). NUMERICAL.
Usage: symjoint.py R0 A0 C0 DMIN NSTART SEED OUT.json   (start: symscan grid point (a, c) at r = R0, normalised coefficients)"""
import sys, json, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import Prob, BH, U, unpack, NV, facet_dists, bary, dump
from rotblock import tau, sample_omega
from symscan import FR
e = np.array([2., -3, 2, -3, 2]); s = np.array([0., 1, 0, -1, 0])
W = {k: 3 * np.eye(5)[k] - (np.eye(5)[0] + np.eye(5)[2] + np.eye(5)[4]) for k in (0, 2, 4)}
L = np.zeros((20, 4))            # P_flat (R^4 coords) = L theta
for k in (0, 2, 4):
    L[4 * k:4 * k + 4, 0] = e @ BH; L[4 * k:4 * k + 4, 1] = W[k] @ BH
L[4:8, 2] = e @ BH; L[4:8, 3] = s @ BH; L[12:16, 2] = e @ BH; L[12:16, 3] = -s @ BH
NS = 4 + 4 + 40 + 2
def full(y):
    z = np.zeros(NV); z[:20] = L @ y[:4]; z[20:64] = y[4:48]; z[64] = y[48]; z[65] = y[49]; return z
Jf = np.zeros((NV, NS)); Jf[:20, :4] = L; Jf[20:64, 4:48] = np.eye(44); Jf[64, 48] = 1; Jf[65, 49] = 1
class SymProb(Prob):
    def eqs(s, y):
        P, b, X, r, T = unpack(full(y)); return np.array([(P[0] ** 2).sum() - r, (P[1] ** 2).sum() - r, T - 1.0])
    def eqs_jac(s, y):
        P, b, X, r, T = unpack(full(y)); J = np.zeros((3, NV))
        J[0, 0:4] = 2 * P[0]; J[0, 64] = -1; J[1, 4:8] = 2 * P[1]; J[1, 64] = -1; J[2, 65] = 1
        return J @ Jf
    rcap = 1.0
    def ineqs(s, y): return np.r_[s.ineq(full(y)), y[1] - 1e-4, y[3] - 1e-4, y[0] - y[2] - 1e-4, s.rcap - y[48]]
    def ineqs_jac(s, y):
        J = s.ineq_jac(full(y)) @ Jf; extra = np.zeros((4, NS)); extra[0, 1] = 1; extra[1, 3] = 1; extra[2, 0] = 1; extra[2, 2] = -1; extra[3, 48] = -1
        return np.vstack([J, extra])
    def run(s, y0, maxiter=2000):
        res = minimize(lambda y: -y[48], y0, jac=lambda y: -np.eye(NS)[48], method='SLSQP',
                       constraints=[{'type': 'eq', 'fun': s.eqs, 'jac': s.eqs_jac}, {'type': 'ineq', 'fun': s.ineqs, 'jac': s.ineqs_jac}],
                       options={'maxiter': maxiter, 'ftol': 1e-12})
        return res.x
if __name__ == '__main__':
    if sys.argv[1].endswith('.json'):
        D0 = json.load(open(sys.argv[1])); dm, out = float(sys.argv[4]), sys.argv[7]
        y0 = np.r_[D0['info']['theta'], np.array(D0['b'])[1:] - D0['b'][0], np.array(D0['X']).ravel(), D0['r'], 1.0]
    else:
        r0, a0, c0, dm, ns, seed, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
        th = np.array([a0 / np.sqrt(30), np.sqrt(r0 - a0 * a0) / np.sqrt(6), c0 / np.sqrt(30), np.sqrt(r0 - c0 * c0) / np.sqrt(2)])
        P = (L @ th).reshape(5, 4); rng = np.random.default_rng(seed)
        t, z = tau(P, U, r0, rng, ns)
        print('start tau(U) =', t, 'd =', facet_dists(P).min(), flush=True)
        if t < 1 - 1e-6: sys.exit(0)
        y0 = np.r_[th, z[:4], z[4:44], r0, 1.0]
    pr = SymProb('maxr', 1.0, dmin=dm)
    if len(sys.argv) > 8: pr.rcap = float(sys.argv[8])
    y = pr.run(y0)
    zf = full(y); info = pr.check(zf); info['ineqmin_sym'] = float(pr.ineqs(y).min()); info['eqv_sym'] = float(np.abs(pr.eqs(y)).max())
    print('result', {k: round(v, 6) for k, v in info.items()}, 'theta', y[:4].tolist(), flush=True)
    dump(zf, dict(info, theta=y[:4].tolist()), out)

