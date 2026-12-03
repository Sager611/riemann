r"""cw_adv.py - CEGAR adversary against Claim H / Rule W (PATCH.md §9) at r = 1/3: bad pair = two points of X in the same W-Voronoi
part at distance >= T (both then have |b| > 0.28 by U1P).  Rule W valid at rotation a iff no bad pair has both b-angles in the
half-open semicircle [a + 180, a + 360).  Moves (for a random valid a): (A) a new point x T-far from an existing point y of the same
part, both b-angles in that semicircle; (B) a new bad pair.  All new points in Omega_3, within 1 - m of X.  Usage: cw_adv.py T ITERS SEED [START]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, ITERS, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); START = sys.argv[4] if len(sys.argv) > 4 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T; MG = 1e-5; BB = 0.28
OUT = f'Borsuk/agents/open3b/out/cwadv_T{T}_s{SEED}.npy'
def vor(Y): return np.argmin(((Y[..., None, :2] - P[:, :2]) ** 2).sum(-1), -1)
def valid_set(X):
    v = vor(X); v[:3] = [0, 1, 2]; ba = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); I, J = np.nonzero(np.triu((D2 >= T2 - 1e-12) & (v[:, None] == v[None]), 1))
    ok = np.ones(360, bool); A = np.arange(360)
    for i, j in zip(I, J):
        ri = (ba[i] - A - 180) % 360; rj = (ba[j] - A - 180) % 360      # position inside [a+180, a+360) iff < 180
        ok &= ~((ri < 180) & (rj < 180))
    return ok, len(I)
def cons_pt(w, X, t):
    return np.r_[R * R - w @ w - t, 1 - ((w[None] - P) ** 2).sum(1) - t, (1 - MG) - ((X[3:] - w) ** 2).sum(1) - t, w[2:] @ w[2:] - (BB + 0.01) ** 2 - t]
def in_semi(w, a, t, pad=3.0):
    c = np.radians(a + 270); h = np.radians(90 - pad)
    return np.cos(np.arctan2(w[3], w[2]) - c) - np.cos(h) - t
def in_part(w, k, t):
    dW = ((w[:2][None] - P[:, :2]) ** 2).sum(1); return np.array([dW[l] - dW[k] - t for l in range(3) if l != k])
X = np.array(P)
if START: X = np.vstack([X, np.load(START)[3:, :4]])
ok, nb = valid_set(X); print(f'start n {len(X)}: valid {ok.sum()}/360, bad pairs {nb}', flush=True); fails = 0; t0 = time.time()
for it in range(ITERS):
    if not ok.any(): print(f'it {it}: ALL ROTATIONS BLOCKED at n {len(X)}', flush=True); break
    a = int(rng.choice(np.flatnonzero(ok))); best = (None, -1)
    ba = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360; v = vor(X); v[:3] = [0, 1, 2]
    cand = [i for i in range(3, len(X)) if (ba[i] - a - 180) % 360 < 180 and X[i, 2:] @ X[i, 2:] > BB ** 2]
    for trial in range(8):
        if cand and trial < 5:
            i = int(rng.choice(cand)); y = X[i]; k = int(v[i])
            def cs(z, y=y, k=k): w, t = z[:4], z[4]; return np.r_[cons_pt(w, X, t), in_semi(w, a, t), in_part(w, k, t), ((w - y) ** 2).sum() - T2 - t]
            ang = np.radians(a + 270 + rng.uniform(-60, 60)); w0 = np.r_[P[k][:2] * rng.uniform(0, 0.5), 0.45 * np.cos(ang), 0.45 * np.sin(ang)]
            r = minimize(lambda z: -z[4], np.r_[w0, -0.2], constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            if cs(r.x).min() >= -1e-10 and r.x[4] > best[1]: best = ([r.x[:4]], r.x[4])
        else:
            k = int(rng.integers(3))
            def cs(z, k=k):
                w1, w2, t = z[:4], z[4:8], z[8]
                return np.r_[cons_pt(w1, X, t), cons_pt(w2, X, t), in_semi(w1, a, t), in_semi(w2, a, t), in_part(w1, k, t), in_part(w2, k, t),
                             ((w1 - w2) ** 2).sum() - T2 - t, 1 - ((w1 - w2) ** 2).sum() - t]
            a1, a2 = np.radians(a + 210 + rng.uniform(-20, 20)), np.radians(a + 330 + rng.uniform(-20, 20))
            w1 = np.r_[P[k][:2] * 0.2, 0.5 * np.cos(a1), 0.5 * np.sin(a1)]; w2 = np.r_[P[k][:2] * 0.2, 0.5 * np.cos(a2), 0.5 * np.sin(a2)]
            r = minimize(lambda z: -z[8], np.r_[w1, w2, -0.2], constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            if cs(r.x).min() >= -1e-10 and r.x[8] > best[1]: best = ([r.x[:4], r.x[4:8]], r.x[8])
    if best[0] is None or best[1] < 1e-7: fails += 1
    else:
        Xn = np.vstack([X] + best[0])
        if ((Xn[:, None] - Xn[None]) ** 2).sum(-1).max() <= 1 + 1e-9: X = Xn; ok, nb = valid_set(X)
        else: fails += 1
    if it % 10 == 0: print(f'it {it}: n {len(X)}, valid {ok.sum()}/360, bad pairs {nb}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if fails >= int(__import__('os').environ.get('MAXF', '200')): break
ok, nb = valid_set(X)
print(f'FINAL n {len(X)}: valid {ok.sum()}/360, bad pairs {nb}; diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.6f}', flush=True)
np.save(OUT, X)
