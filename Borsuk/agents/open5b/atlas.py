"""atlas.py — KKM threshold of a finite ATLAS of frames with per-K choice (frame AND offsets chosen after seeing K) at a fixed configuration
(agent open5b). By Theorem KKM per frame, the atlas rule fails on K at level T iff K contains, for every frame V_i, a <= 10-point blocking
set B_i (one offset b_i, a far pair strictly inside each cell); so the atlas threshold is the sup of T over admissible UNIONS B_1 u ... u B_m
(all 10m points in Omega5, pairwise <= 1). NUMERICAL (SLSQP from individual blockers, multi-start). Usage: atlas.py CONF.json FRAMES NSTART SEED
FRAMES: comma list of 'U' (aligned), 'pow' (contacts), 'F+1-1' 'F-1+1' 'F-1-1' (S3xS2 equivariant frames), 'antiU'."""
import sys, json, time, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U, PAIRS
from rotblock import tau, sample_omega, ineq_f, ineq_j
def frames(P, names):
    out = []
    for nm in names:
        if nm == 'U': out.append(U)
        elif nm == 'antiU': out.append(-U)
        elif nm == 'pow': out.append(P / np.linalg.norm(P, axis=1, keepdims=True))
        elif nm.startswith('F'):
            from symscan import FR
            out.append(FR[nm[1:]])
    return out
def solve_atlas(P, r, Vs, starts, gam=2e-4, slack=1e-7, eps_in=1e-6):
    m = len(Vs); n = 44 * m + 1
    def split(z): return [z[44 * i:44 * i + 44] for i in range(m)], z[-1]
    def cons(z):
        parts, T = split(z); out = []
        for i in range(m): out.append(ineq_f(np.r_[parts[i], T], P, Vs[i], r, gam, slack, eps_in))
        Xs = [parts[i][4:].reshape(10, 4) for i in range(m)]
        for i in range(m):
            for j in range(i + 1, m):
                out.append((1 - slack - ((Xs[i][:, None, :] - Xs[j][None]) ** 2).sum(2)).ravel())
        return np.concatenate(out)
    def jac(z):
        parts, T = split(z); rows = []
        for i in range(m):
            J = ineq_j(np.r_[parts[i], T], P, Vs[i], r, gam, slack, eps_in)
            Jf = np.zeros((J.shape[0], n)); Jf[:, 44 * i:44 * i + 44] = J[:, :44]; Jf[:, -1] = J[:, 44]; rows.append(Jf)
        Xs = [parts[i][4:].reshape(10, 4) for i in range(m)]
        for i in range(m):
            for j in range(i + 1, m):
                Jc = np.zeros((100, n))
                for a in range(10):
                    for b in range(10):
                        d = Xs[i][a] - Xs[j][b]; k = a * 10 + b
                        Jc[k, 44 * i + 4 + 4 * a:44 * i + 8 + 4 * a] = -2 * d; Jc[k, 44 * j + 4 + 4 * b:44 * j + 8 + 4 * b] = 2 * d
                rows.append(Jc)
        return np.vstack(rows)
    best = (-1, None)
    for z0 in starts:
        res = minimize(lambda z: -z[-1], z0, jac=lambda z: np.r_[np.zeros(n - 1), -1.0], method='SLSQP',
                       constraints=[{'type': 'ineq', 'fun': cons, 'jac': jac}], options={'maxiter': 600, 'ftol': 1e-12})
        if cons(res.x).min() > -1e-8 and res.x[-1] > best[0]: best = (float(res.x[-1]), res.x)
    return best
if __name__ == '__main__':
    C = json.load(open(sys.argv[1])); P = np.array(C['P']); r = C['r']; names = sys.argv[2].split(','); ns, seed = int(sys.argv[3]), int(sys.argv[4])
    Vs = frames(P, names); rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r, 40000); t0 = time.time()
    singles = []
    for V in Vs:
        t, z = tau(P, V, r, rng, 16, Z=Z); singles.append(t)
    starts = []
    for k in range(ns):
        parts = []
        for V in Vs:
            t, z = tau(P, V, r, rng, 4, Z=Z, stop=0.9)          # quick individual blockers at level ~0.9 as starting points
            parts.append(z[:44] if z is not None else np.r_[np.zeros(4), 0.3 * rng.normal(size=40)])
        starts.append(np.r_[np.concatenate(parts), 0.5])
    best = solve_atlas(P, r, Vs, starts)
    print(json.dumps({'conf': sys.argv[1], 'frames': names, 'single_tau': [round(s, 5) for s in singles], 'atlas_tau': round(best[0], 5), 'nstart': ns, 'sec': round(time.time() - t0, 1)}), flush=True)

