"""blockopt_ball.py - blockopt for the CONTACT-FREE ball relaxation (open3b): blocking configuration = pairs (x_m, y_m) in the closed ball
B(0, sqrt(r1)), all pairwise distances <= 1, x_m, y_m in one closed cell of fan m, |x_m - y_m| >= T.  If none exists for a family, Lemma
FF splits EVERY set of diameter <= 1 in that ball (every Open3 crux set at every r <= r1, any triangle) with margin T.
Family: FAMILY.npy or 'haarM:SEED' (M Haar fans).  Usage: blockopt_ball.py FAMILY r1 T SEED NSTART
ORIGINAL DOC: blockopt.py - strong heuristic adversary for a FIXED family of central fans (open3b): find a blocking configuration (Lemma FF)
by SLSQP from random starts: maximise t s.t. |x_m - y_m|^2 >= t, pairwise distances <= 1 (with contacts), points in Omega_3, x_m, y_m in
a chosen cell k_m of fan m.  Family regenerated exactly as in bb_block.py (seed, M).  Usage: blockopt.py M T SEED NSTART"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
R1 = float(sys.argv[2]); T, seed, NST = float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); DELTA = 0.0
if sys.argv[1].startswith('haar'):
    _M, _s = sys.argv[1][4:].split(':'); _r = np.random.default_rng(int(_s)); FAM = []
    _E5 = np.eye(5) - 0.2; _U, _S, _V = np.linalg.svd(_E5); _V5 = _U[:, :4] * _S[:4]; _V5 /= np.linalg.norm(_V5, axis=1, keepdims=True)
    for _ in range(int(_M)):
        _A = _r.normal(size=(4, 4)); _Q, _Rr = np.linalg.qr(_A); _Q = _Q * np.sign(np.diag(_Rr)); FAM.append(_V5 @ _Q.T)
    FAM = np.array(FAM); np.save(f'Borsuk/agents/open3b/out/haarfam_M{_M}_s{_s}.npy', FAM)
else: FAM = np.load(sys.argv[1])
M = len(FAM)
rng = np.random.default_rng(seed); R = np.sqrt(R1); P = np.zeros((0, 4)); t0 = time.time()
if len(sys.argv) > 6:
    P = np.load(sys.argv[6])[:3, :4]; R = float(np.sqrt((P * P).sum(1)).max()); R1 = R * R
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
fans = list(FAM); TAG = sys.argv[1].split('/')[-1].replace('.npy', '').replace(':', '_')
rng2 = np.random.default_rng(1000 + seed)
iu = np.triu_indices(2 * M, 1)
def run(cells, z0):
    n = 2 * M
    def unpack(v): return v[:-1].reshape(n, 4), v[-1]
    cons = []
    def far(v):
        z, t = unpack(v); return np.array([np.sum((z[2 * m] - z[2 * m + 1]) ** 2) - t for m in range(M)])
    def comp(v):
        z, t = unpack(v); D2 = np.sum((z[:, None] - z[None]) ** 2, -1); return 1 - D2[iu]
    def cont(v):
        z, t = unpack(v); return np.r_[R * R - np.sum(z * z, 1), (1 - np.sum((z[:, None] - P[None]) ** 2, -1)).ravel()]
    def cell(v):
        z, t = unpack(v); out = []
        for m in range(M):
            D = fans[m]; k = cells[m]
            for p in (2 * m, 2 * m + 1): out.extend(z[p] @ (D[k] - D[np.arange(5) != k]).T - DELTA)
        return np.array(out)
    cons = [{'type': 'ineq', 'fun': f} for f in (far, comp, cont, cell)]
    v0 = np.r_[z0.ravel(), 0.5]
    r = minimize(lambda v: -v[-1], v0, method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-10})
    z, t = unpack(r.x)
    ok = (np.all(comp(r.x) >= -1e-7) and np.all(cont(r.x) >= -1e-7) and np.all(cell(r.x) >= -1e-7))
    return (np.sqrt(max(t, 0)) if ok else 0.0), z
best = (0, None)
def greedy_init():
    """sequential: for each fan (random order) pick the far pair (cell k, |x-y| in [T,1]) least incompatible with points so far"""
    placed = [p for p in P]; cells = np.zeros(M, int); z0 = [None] * (2 * M)
    for m in rng2.permutation(M):
        D = fans[m]
        Y = rng2.normal(size=(3000, 4)); Y /= np.linalg.norm(Y, axis=1, keepdims=True); Y *= R * rng2.uniform(0.88, 1, (3000, 1)) ** 0.5
        if len(P): Y = Y[np.all(np.sum((Y[:, None] - P[None]) ** 2, -1) <= 1, 1)]
        cl = np.argmax(Y @ D.T, 1); Pl = np.array(placed) if placed else np.zeros((0, 4))
        pen = np.sum(np.maximum(np.sqrt(np.sum((Y[:, None] - Pl[None]) ** 2, -1)) - 1, 0), 1) if len(Pl) else np.zeros(len(Y))
        best = (np.inf, None)
        for k in range(5):
            Yk = Y[cl == k]; pk = pen[cl == k]
            if len(Yk) < 2: continue
            o = np.argsort(pk)[:300]; Yk, pk = Yk[o], pk[o]
            Dm = np.sqrt(np.sum((Yk[:, None] - Yk[None]) ** 2, -1)); ok = (Dm >= min(T, 0.95)) & (Dm <= 1)
            if not ok.any(): continue
            tot = np.where(ok, pk[:, None] + pk[None, :], np.inf); i, j = np.unravel_index(np.argmin(tot), tot.shape)
            if tot[i, j] < best[0]: best = (tot[i, j], (k, Yk[i], Yk[j]))
        if best[1] is None: return None
        k, a, b = best[1]; cells[m] = k; z0[2 * m] = a; z0[2 * m + 1] = b; placed += [a, b]
    return cells, np.array(z0)
for s in range(NST):
    gi = greedy_init()
    if gi is None: continue
    cells, z0 = gi
    val, z = run(cells, z0)
    if val > best[0]: best = (val, z, cells.copy())
    if s % 100 == 0: print(f'start {s}: best min far-pair length {best[0]:.4f} (need >= {T}); {time.time()-t0:.0f}s', flush=True)
    if best[0] >= T: print('BLOCKING CONFIGURATION FOUND', best[2]); np.save(f'Borsuk/agents/open3b/out/blockball_{TAG}_r{R1:.4f}_c{len(P)}_T{T}_s{seed}.npy', np.vstack([P, best[1]])); break
print('final best', best[0])




