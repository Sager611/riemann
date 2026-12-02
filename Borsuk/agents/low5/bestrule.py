"""bestrule.py — optimise contact-determined convex rules for one five-contact configuration (agent low5). NUMERICAL.
Rules: central/apex fans (rotation Q, apex a; 10 params), power diagrams of the contacts (4 weights), general power
diagrams of 5 free sites (24 params). Objective = max cell diameter of Omega5 ∩ cell (alternating supports, warm starts)."""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import *
from fd import cells_diam2
from scipy.optimize import minimize
from scipy.linalg import expm
U5 = simplex_dirs()
def skew(z):
    S = np.zeros((4, 4)); iu = np.triu_indices(4, 1); S[iu] = z; return S - S.T
def site_cells(S, W):
    Hs = []
    for i in range(5):
        A = np.array([S[j] - S[i] for j in range(5) if j != i]); b = np.array([(S[j] @ S[j] - W[j] - S[i] @ S[i] + W[i]) / 2 for j in range(5) if j != i])
        Hs.append((A, b))
    return Hs
class Evaluator:
    def __init__(self, P, r, nstart=6, iters=20, mem=4):
        self.P, self.r, self.ns, self.it, self.mem = P, r, nstart, iters, mem
        self.dirs = [[] for _ in range(5)]; self.n = 0
    def __call__(self, Hs, final=False):
        k = self.mem; U0 = np.zeros((5, k, 4))
        for i in range(5):
            for j, u in enumerate(self.dirs[i][-k:]): U0[i, j] = u
        w, xp, xm = cells_diam2(self.P, self.r, Hs, U0, nstart=(24 if final else self.ns), iters=(30 if final else self.it), seed=17)
        w = np.where(w < 0, 0.0, w)
        for i in range(5):
            if w[i] > 0.9:
                v = xp[i] - xm[i]; nv = np.linalg.norm(v)
                if nv > 0: self.dirs[i].append(v / nv)
        self.n += 1
        return float(w.max()), w
def opt_fan(ev, Q0, a0=None, maxfev=800):
    a0 = np.zeros(4) if a0 is None else a0
    f = lambda z: ev(fan_cells(U5 @ (expm(skew(z[:6])) @ Q0).T, a0 + z[6:10]))[0]
    best = None
    for rep in range(3):
        z0 = np.zeros(10) if best is None else best.x
        res = minimize(f, z0, method='Nelder-Mead', options={'maxfev': maxfev, 'xatol': 1e-6, 'fatol': 1e-7, 'initial_simplex': np.vstack([z0, z0 + (0.05 / (rep + 1)) * np.eye(10)])})
        if best is None or res.fun < best.fun: best = res
    Q = expm(skew(best.x[:6])) @ Q0; a = a0 + best.x[6:10]
    v, w = ev(fan_cells(U5 @ Q.T, a), final=True)
    return v, w, Q, a
def opt_pow(ev, w0, maxfev=600):
    f = lambda z: ev(power_cells(ev.P, np.r_[0.0, z]))[0]
    z0 = w0[1:] - w0[0]
    res = minimize(f, z0, method='Nelder-Mead', options={'maxfev': maxfev, 'initial_simplex': np.vstack([z0, z0 + 0.02 * np.eye(4)])})
    v, w = ev(power_cells(ev.P, np.r_[0.0, res.x]), final=True)
    return v, w, np.r_[0.0, res.x]
def opt_sites(ev, S0, W0, maxfev=2500):
    f = lambda z: ev(site_cells(z[:20].reshape(5, 4), np.r_[0.0, z[20:]]))[0]
    z0 = np.r_[S0.ravel(), W0[1:] - W0[0]]
    best = None
    for rep in range(2):
        zz = z0 if best is None else best.x
        res = minimize(f, zz, method='Nelder-Mead', options={'maxfev': maxfev, 'initial_simplex': np.vstack([zz, zz + (0.03 / (rep + 1)) * np.eye(24)])})
        if best is None or res.fun < best.fun: best = res
    v, w = ev(site_cells(best.x[:20].reshape(5, 4), np.r_[0.0, best.x[20:]]), final=True)
    return v, w, best.x
def procrustes(P):
    """rotation Q minimising sum |Q u_a - p_a/|p_a||^2 (fan aligned with the contacts)."""
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
    M = Ph.T @ U5; Uu, _, Vt = np.linalg.svd(M); Q = Uu @ Vt
    if np.linalg.det(Q) < 0: Uu[:, -1] *= -1; Q = Uu @ Vt
    return Q
if __name__ == '__main__':
    src = sys.argv[1]; idx = int(sys.argv[2]); nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    rows = [json.loads(l) for l in open(src) if l.startswith('{"r"')]
    t = rows[idx]; P = np.array(t['P']); r = t['r']; rng = np.random.default_rng(idx + 1000)
    ev = Evaluator(P, r); t0 = time.time(); rec = {'src': src, 'idx': idx, 'r': r, 'd': t['d'], 'lam': t['lam']}
    v, w = ev(contact_cells(P), final=True); rec['cc'] = round(v, 5)
    # fans: Procrustes-aligned, anti-aligned, and the best of nrand random rotations
    cands = [procrustes(P), -procrustes(P)]
    sc = []
    for s in range(nrand):
        Q = rand_rot(rng); sc.append((ev(fan_cells(U5 @ Q.T))[0], Q))
    sc.sort(key=lambda z: z[0]); cands += [z[1] for z in sc[:3]]
    best = (9, None, None, None)
    for Q0 in cands:
        v, w, Q, a = opt_fan(ev, Q0)
        if v < best[0]: best = (v, w, Q, a)
    rec['fan'] = round(best[0], 5); rec['fanQ'] = best[2].tolist(); rec['fana'] = best[3].tolist()
    pw = opt_pow(ev, np.zeros(5)); rec['pow'] = round(pw[0], 5); rec['powW'] = pw[2].tolist()
    # general power diagrams from the best fan (sites apex + 0.2 Q u) and from the contacts with the best weights
    S0 = best[3] + 0.2 * U5 @ best[2].T
    g1 = opt_sites(ev, S0, np.zeros(5)); g2 = opt_sites(ev, P.copy(), pw[2])
    g = g1 if g1[0] < g2[0] else g2
    rec['gpd'] = round(g[0], 5); rec['gpdz'] = g[2].tolist(); rec['evals'] = ev.n; rec['sec'] = round(time.time() - t0, 1)
    print(json.dumps(rec), flush=True)
