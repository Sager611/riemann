# Landscape: best sampled simplex fan (rotation + apex) on Tolmachev's H(u) for a list of random u with rho(u) >= 0.3.
import numpy as np, sys, json, time
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
from p5_T import H_params
seed, count = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
done = 0
while done < count:
    u = [float(rng.uniform(0.19, 1.0))] + [float(x) for x in rng.uniform(0, 1, 3)]
    rho, P = H_params(u)
    if rho < 0.3: continue
    _, P, cuts = body({'u': u})
    S = np.concatenate([boundary(rho, P, cuts, 3000, rng), interior(rho, P, cuts, 600, rng)]); n = len(S)
    D = np.empty((n, n), np.float32)
    for i0 in range(0, n, 500): D[i0:i0 + 500] = d2(S[i0:i0 + 500], S)
    def phi(z):
        l = np.argmax((S - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1); m = 0.0
        for j in range(5):
            idx = np.flatnonzero(l == j)
            if len(idx) > 1: m = max(m, float(D[np.ix_(idx, idx)].max()))
        return np.sqrt(m)
    best = 9
    for rs in range(4):
        z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(200):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.93
            if sig[0] < 1e-3: break
        best = min(best, f)
    print(json.dumps({'u': [round(x, 3) for x in u], 'rho': round(float(rho), 4), 'best_fan': round(best, 4)}), flush=True); done += 1
