"""Minimal circumradius of all-bad direction sets: K points V on S^2 inside the closed cap {<v, e3> >= cos R} such that
every point is bad (max azimuth gap of the others around it <= 90 deg), optionally with pairwise angles <= GAM.
Bisection on R (degrees) by stochastic local search; prints the smallest R found feasible.
Usage: q1_circ.py K GAM RESTARTS SEED STEPS RLO RHI ITERS"""
import sys, json, numpy as np
K, GAM, RS, seed, STEPS, RLO, RHI, IT = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7]), int(sys.argv[8])
rng = np.random.default_rng(seed); cG = np.cos(np.radians(GAM)); LAM = 1e4; e3 = np.array([0, 0, 1.0])
def nrm(V): return V / np.linalg.norm(V, axis=-1, keepdims=True)
def maxgap_i(V, i):
    v = V[i]; W = np.delete(V, i, 0); P = W - np.outer(W @ v, v)
    keep = np.linalg.norm(P, axis=1) > 1e-9; P = P[keep]
    if len(P) == 0: return 360.0
    a = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = a - (a @ v) * v; e1 /= np.linalg.norm(e1); e2 = np.cross(v, e1)
    ang = np.sort(np.degrees(np.arctan2(P @ e2, P @ e1)) % 360)
    return float(np.max(np.diff(np.r_[ang, ang[0] + 360])))
iu = np.triu_indices(K, 1)
def F(V, cR):
    g = np.array([maxgap_i(V, i) for i in range(K)]); G = (V @ V.T)[iu]
    return float(np.sum(np.maximum(g - 90, 0) ** 2) + LAM * np.sum(np.maximum(cR - V @ e3, 0) ** 2) + LAM * np.sum(np.maximum(cG - G, 0) ** 2))
def feasible(R):
    cR = np.cos(np.radians(R)); best = 1e18; bestV = None
    for r in range(RS):
        V = nrm(rng.normal(size=(K, 3)) + 1.5 * e3); f = F(V, cR); step = 0.3
        for it in range(STEPS):
            i = int(rng.integers(K)); Vn = V.copy(); Vn[i] = nrm(V[i] + step * rng.normal(size=3))
            fn = F(Vn, cR)
            if fn <= f: V, f = Vn, fn
            if it % 2000 == 1999: step = max(step * 0.7, 1e-4)
            if f < 1e-12: break
        if f < best: best, bestV = f, V
        if best < 1e-12: break
    return best < 1e-12, bestV
lo, hi = RLO, RHI; bestV = None
ok, V = feasible(hi)
if not ok: print(json.dumps({'K': K, 'GAM': GAM, 'R_hi_infeasible': hi})); sys.exit()
bestV = V
for i in range(IT):
    mid = (lo + hi) / 2; ok, V = feasible(mid)
    if ok: hi, bestV = mid, V
    else: lo = mid
np.save('Borsuk/agents/sph/out/q1circ_K%d_G%g_s%d.npy' % (K, GAM, seed), bestV)
G = bestV @ bestV.T; np.fill_diagonal(G, 2)
print(json.dumps({'K': K, 'GAM': GAM, 'R_feasible': round(hi, 3), 'R_infeasible_found': round(lo, 3), 'diam': round(float(np.degrees(np.arccos(max(G.min(), -1)))), 2)}), flush=True)
