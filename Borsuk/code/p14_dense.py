# Dense check of the multi-fan certificate: fans optimised on a 4,800-point sample; critical pairs (same cone, distance
# >= cthr) recomputed on a dense sample (Nb boundary + Nb/5 interior points); randomized greedy adversary with restarts tries
# to pick one critical pair per fan with all cross distances <= kthr.  Reports the best number of fans blocked.
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg, nfan, seed, cthr, kthr, Nb, restarts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
S = np.concatenate([boundary(rho, P, cuts, 4000, rng), interior(rho, P, cuts, 800, rng)]); n = len(S)
D = np.empty((n, n), np.float32)
for i0 in range(0, n, 500): D[i0:i0 + 500] = d2(S[i0:i0 + 500], S)
def phi(z):
    l = np.argmax((S - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1); m = 0.0
    for j in range(5):
        idx = np.flatnonzero(l == j)
        if len(idx) > 1: m = max(m, float(D[np.ix_(idx, idx)].max()))
    return np.sqrt(m)
fans = []
for k in range(nfan):
    z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
    for it in range(250):
        Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
        if fs[o] < f: z, f = Z[o], fs[o]
        else: sig *= 0.93
        if sig[0] < 1e-3: break
    fans.append(z)
del D
T = np.concatenate([boundary(rho, P, cuts, Nb, rng), interior(rho, P, cuts, Nb // 5, rng)]); N = len(T)
crit = []
for k, z in enumerate(fans):
    l = np.argmax((T - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1); pr = []
    for j in range(5):
        idx = np.flatnonzero(l == j); Y = T[idx]
        for i0 in range(0, len(Y), 800):
            M = d2(Y[i0:i0 + 800], Y); a, b = np.nonzero(M >= cthr * cthr); m = b > a + i0
            pr += list(zip(idx[a[m] + i0].tolist(), idx[b[m]].tolist()))
    crit.append(np.array(pr, dtype=np.int64).reshape(-1, 2))
    print(json.dumps({'fan': k, 'dense_critical_pairs': len(pr)}), flush=True)
lim = kthr * kthr; best = 0; t0 = time.time()
for rs in range(restarts):
    order = rng.permutation(nfan); chosen = []; pts = np.zeros((0, 4))
    for k in order:
        C = crit[k]
        if len(C) == 0: continue
        cand = C if len(C) <= 20000 else C[rng.choice(len(C), 20000, replace=False)]
        if len(pts):
            ok = (d2(T[cand[:, 0]], pts) <= lim).all(1) & (d2(T[cand[:, 1]], pts) <= lim).all(1); cand = cand[ok]
        if len(cand) == 0: continue
        # prefer pairs whose points are close to the centroid of already chosen points (keeps room)
        if len(pts): sc = ((T[cand[:, 0]] - pts.mean(0)) ** 2).sum(1) + ((T[cand[:, 1]] - pts.mean(0)) ** 2).sum(1); pick = cand[np.argsort(sc)[rng.integers(0, min(5, len(cand)))]]
        else: pick = cand[rng.integers(0, len(cand))]
        chosen.append(k); pts = np.vstack([pts, T[pick[0]], T[pick[1]]])
    best = max(best, len(chosen))
    if rs % 20 == 0: print(json.dumps({'restart': rs, 'blocked': len(chosen), 'best': best, 'of': nfan, 'sec': round(time.time() - t0)}), flush=True)
    if best == nfan: break
print(json.dumps({'final_best_blocked': best, 'of': nfan, 'dense_points': N, 'cthr': cthr, 'kthr': kthr}), flush=True)
