"""cafan.py - contact-aligned regular simplex fans F(phi, c) at the crux (open3b).
v_k = cos(tau) p_k/R + sin(tau) g (k = 0,1,2), sin^2 tau = 1/6, g = (0,0,cos phi, sin phi);
v_3, v_4 = -sqrt(3/8) g +- sqrt(5/8) g_perp.  Cells: argmax <x - c, v_i>.
Mode 'eval': best F(phi, c) on given sets (phi grid + Nelder-Mead on (phi, c)).
Mode 'adv': adversary growing admissible X against the family (phi grid x apex search).  Usage: cafan.py eval files... | cafan.py adv T ROUNDS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
rng = np.random.default_rng(int(sys.argv[4]) if sys.argv[1] == 'adv' else 0)
st = np.sqrt(1 / 6); ct = np.sqrt(5 / 6)
def dirs(phi):
    g = np.array([0, 0, np.cos(phi), np.sin(phi)]); gp = np.array([0, 0, -np.sin(phi), np.cos(phi)])
    V = [ct * np.r_[c3b.P2[k] / c3b.R, 0, 0] + st * g for k in range(3)]
    V += [-np.sqrt(3 / 8) * g + np.sqrt(5 / 8) * gp, -np.sqrt(3 / 8) * g - np.sqrt(5 / 8) * gp]
    return np.array(V)
def worst(X, D, prm):
    V = dirs(prm[0]); cl = np.argmax((X - prm[1:5]) @ V.T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
def best_fan(X, D, ngrid=72, nloc=4):
    cands = []
    for phi in np.linspace(0, 2 * np.pi, ngrid, endpoint=False):
        prm = np.r_[phi, 0, 0, 0, 0]; cands.append((worst(X, D, prm), prm))
    cands.sort(key=lambda t: t[0]); out = cands[0]
    for val, prm in cands[:nloc]:
        res = minimize(lambda p: worst(X, D, p), prm, method='Nelder-Mead', options={'maxiter': 600, 'initial_simplex': np.vstack([prm] + [prm + np.eye(5)[i] * (0.1 if i == 0 else 0.05) for i in range(5)])})
        if res.fun < out[0]: out = (res.fun, res.x)
    return out
if sys.argv[1] == 'eval':
    for f in sys.argv[2:]:
        X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f); D = np.sqrt(c3b.dist2(X))
        val, prm = best_fan(X, D)
        print(f.split('/')[-1], len(X), 'best contact-aligned fan', round(val, 4), 'phi', round(np.degrees(prm[0]) % 360, 1), 'apex', np.round(prm[1:5], 3), flush=True)
else:
    T, ROUNDS = float(sys.argv[2]), int(sys.argv[3])
    X = c3b.P.copy()
    for rnd in range(ROUNDS):
        D = np.sqrt(c3b.dist2(X)); val, prm = best_fan(X, D, 72, 3)
        if rnd % 5 == 0: print(f'round {rnd} n={len(X)} best fan {val:.4f}', flush=True)
        if val >= T: print(f'BLOCKED (numerical) n={len(X)} best {val:.4f}', flush=True); break
        # candidates; score = number of grid fans (phi grid, apex 0 and apex = best) pushed over T
        n = 3000; d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
        r = c3b.R * np.where(rng.uniform(size=n) < 0.4, 1.0, rng.uniform(0, 1, n) ** 0.25); Z = d * r[:, None]
        xi = rng.integers(len(X), size=n); u = rng.normal(size=(n, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
        Z = np.vstack([Z, X[xi] + u * rng.uniform(T, 1.0, size=(n, 1))])
        Z = Z[(np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)]
        if len(Z) == 0: break
        DZ = np.sqrt(c3b.dist2(Z, X)); score = np.zeros(len(Z))
        fans = [np.r_[phi, 0, 0, 0, 0] for phi in np.linspace(0, 2 * np.pi, 36, endpoint=False)] + [prm]
        for p in fans:
            V = dirs(p[0]); clX = np.argmax((X - p[1:5]) @ V.T, 1); clZ = np.argmax((Z - p[1:5]) @ V.T, 1)
            wX = worst(X, D, p)
            if wX >= T: continue
            for k in range(5):
                I = np.flatnonzero(clX == k); J = np.flatnonzero(clZ == k)
                if len(I) and len(J): m = DZ[np.ix_(J, I)].max(1); score[J] += (m >= T) * (3.0 if p is prm else 1.0) + 0.001 * m
        X = np.vstack([X, Z[int(np.argmax(score))]])
    np.save(f'Borsuk/agents/open3b/out/cafan_adv_{T}_s{sys.argv[4]}.npy', X)
    D = np.sqrt(c3b.dist2(X)); val, prm = best_fan(X, D, 144, 6); print('final n', len(X), 'best fan (fine search)', round(val, 4), 'adm', c3b.admissible(X, 1e-9))

