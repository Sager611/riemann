"""anchorfan.py — one-anchor set-dependent fan rule for five contacts (agent low5; NUMERICAL). Rule: fix a direction e (from the
contacts); for K let a = argmax_{x in K} <x, e> (the anchor); then K ⊂ Ω(a) = Ω5 ∩ B̄(a, 1) ∩ {<x, e> <= <a, e>}; use the best central
simplex fan (rotation + apex) for the CONVEX body Ω(a). The rule works at the configuration iff max over anchors a ∈ Ω5 of
min over fans of max cone diameter of Ω(a) is < 1. Samples anchors (levels t = <a, e> on a grid, random points of the slice
Ω5 ∩ {<x, e> = t}), light fan search per anchor, then refines the worst anchors. Usage: anchorfan.py CONF.json E_MODE NA seed OUT.json
E_MODE: 'antilight' (e = -p_m/|p_m|, m = argmin λ), 'light' (e = +p_m/|p_m|), or an integer m (e = -p_m/|p_m|)."""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells, rand_rot, bary0
from fd import cells_diam2
from scipy.optimize import minimize
from scipy.linalg import expm
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); MODE = sys.argv[2]; NA = int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4])); OUT = sys.argv[5]; R = np.sqrt(r); U5 = simplex_dirs(); t0 = time.time()
lam = bary0(P); m = int(np.argmin(lam)) if MODE in ('antilight', 'light') else int(MODE)
e = P[m] / np.linalg.norm(P[m]) * (1 if MODE == 'light' else -1)
def skew(z):
    S = np.zeros((4, 4)); iu = np.triu_indices(4, 1); S[iu] = z; return S - S.T
def body_val(a, Q, c, ns=4, it=14, seed=3):
    Hs = fan_cells(U5 @ Q.T, c); Hs = [(np.vstack([A, e[None]]), np.r_[b, a @ e]) for A, b in Hs]
    w, _, _ = cells_diam2(P, r, Hs, None, nstart=ns, iters=it, seed=seed, extra_balls=[(a, 1.0)])
    return float(np.where(w < 0, 0, w).max())
def best_fan(a, nrand=150, fev=250, strong=False):
    cands = []
    for _ in range(nrand):
        Q = rand_rot(rng)
        if rng.uniform() < 0.5: Q[:, 0] = -Q[:, 0]
        cands.append((body_val(a, Q, np.zeros(4)), Q))
    cands.sort(key=lambda t: t[0]); best = (cands[0][0], cands[0][1], np.zeros(4))
    for v0, Q0 in cands[:2]:
        f = lambda z: body_val(a, expm(skew(z[:6])) @ Q0, z[6:])
        res = minimize(f, np.zeros(10), method='Nelder-Mead', options={'maxfev': fev, 'initial_simplex': np.vstack([np.zeros(10), 0.04 * np.eye(10)])})
        if res.fun < best[0]: best = (res.fun, expm(skew(res.x[:6])) @ Q0, res.x[6:])
    if strong: return body_val(a, best[1], best[2], ns=24, it=30, seed=17), best
    return best[0], best
def in_omega(x): return x @ x <= r and (((x - P) ** 2).sum(1) <= 1).all()
# anchor levels: t from min to max of <x, e> over Omega5
Z = rng.normal(size=(200000, 4)); Z /= np.linalg.norm(Z, axis=1, keepdims=True); Z *= R * rng.uniform(0, 1, (200000, 1)) ** 0.25
Z = Z[((Z[:, None] - P[None]) ** 2).sum(2).max(1) <= 1]; te = Z @ e
lo, hi = float(np.quantile(te, 0.02)), float(te.max())
anchors = []
for k in range(NA):
    t = lo + (hi - lo) * rng.uniform() ** 0.5          # bias toward deep anchors
    S = Z[np.abs(te - t) < 0.01]
    if len(S) == 0: continue
    anchors.append(S[rng.integers(len(S))])
res = []
for a in anchors:
    v, _ = best_fan(a); res.append((v, a)); 
res.sort(key=lambda t: -t[0])
out = []
for v, a in res[:6]:
    vs, b = best_fan(a, nrand=600, fev=700, strong=True); out.append({'anchor_t': round(float(a @ e), 4), 'anchor_r': round(float(np.linalg.norm(a) / R), 4), 'fast': round(v, 5), 'strong': round(vs, 5)})
vals = np.array([v for v, _ in res])
print(json.dumps({'conf': sys.argv[1], 'r': r, 'mode': MODE, 'm': m, 'n_anchors': len(res), 'fast_quantiles': [round(float(q), 4) for q in np.quantile(vals, [0.5, 0.9, 1.0])], 'worst': out, 'sec': round(time.time() - t0)}))
json.dump({'worst_anchors': [a.tolist() for _, a in res[:6]], 'summary': out}, open(OUT, 'w'))
