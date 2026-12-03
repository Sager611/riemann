r"""ru_adv.py - greedy adversary against Rule U'' (PATCH.md §8) at r = 1/3.  Candidates: R2 gadgets (a Voronoi-side point z with
|b| in [0.28, 0.4) plus 2-3 patch points with |b| >= 0.4 T-far from z, b's spread around -b(z)), poles, crowns, star points and
perturbations; all admissible.  Score = currently valid choices invalidated.  Usage: ru_adv.py T STEP NC STEPS SEED [START]"""
import sys, itertools, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
T, STEP, NC, NSTEP, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
START = sys.argv[6] if len(sys.argv) > 6 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; BP = 0.4; T2 = T * T
OUT = f'Borsuk/agents/open3b/out/ruadv_T{T}_s{SEED}.npy'
A3 = np.vstack([P.T[:2], np.ones(3)])
MAPS = []
for k1, k2 in itertools.permutations(range(3), 2):
    for perm in set(itertools.permutations([3, 4, k1, k2])): MAPS.append(perm)
CH = [(a, mp) for a in np.arange(0, 90, STEP) for mp in MAPS]
def evaluate(X, idx):
    n = len(X); b = X[:, 2:]; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    mu = np.linalg.solve(A3, np.vstack([X[:, :2].T, np.ones(n)])).T; vor = np.argmax(mu, 1); vor[:3] = [0, 1, 2]
    nc = np.ones(n, bool); nc[:3] = False; Pm = nc & (bn >= BP); V = nc & ~Pm
    sq = (X * X).sum(1); D2 = sq[:, None] + sq[None] - 2 * X @ X.T; adj = D2 >= T2 - 1e-12; np.fill_diagonal(adj, False)
    nb = [np.flatnonzero(adj[i]) for i in range(n)]; farc = adj[:, :3]
    E = np.argwhere(np.triu(adj, 1)); ok_out = np.zeros(len(idx), bool)
    for t, c in enumerate(idx):
        a, mp = CH[c]; q = ((((ba - a) % 360) // 90).astype(int)) % 4
        k3 = [k for k in range(3) if k not in mp][0]; bor = [x for x in mp if x < 3]
        col = vor.copy(); col[Pm] = np.array(mp)[q[Pm]]
        def move(i, opts):
            for cc in opts:
                if not np.any(col[nb[i]] == cc): col[i] = cc; return True
            return False
        ok = True
        for i in np.flatnonzero(Pm):
            k = col[i]
            if k in bor and farc[i, k]:
                if not move(i, [k3, 3, 4]): ok = False; break
        if ok:
            for i in np.flatnonzero(V):
                k = col[i]
                if k in bor and np.any(Pm[nb[i]] & (col[nb[i]] == k)):
                    if move(i, [3, 4, k3]): continue
                    for j in nb[i][Pm[nb[i]] & (col[nb[i]] == k)]:
                        if not move(j, [k3, 3, 4]): ok = False; break
                    if not ok: break
        if ok:
            for i in np.flatnonzero(Pm):
                if np.any(col[nb[i]] == col[i]):
                    if not move(i, [k3, 3, 4]): ok = False; break
        ok_out[t] = ok and not np.any(col[E[:, 0]] == col[E[:, 1]])
    return ok_out
def in_omega(Y): return (np.sum(Y * Y, 1) <= R * R) & np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1, 1)
def rand_omega(k, bmin=0.0, bmax=1.0):
    out = []
    while len(out) < k:
        Y = rng.uniform(-R, R, size=(4000, 4)); Y = Y[in_omega(Y)]; bn = np.linalg.norm(Y[:, 2:], axis=1)
        out += list(Y[(bn >= bmin) & (bn < bmax)])
    return np.array(out[:k])
def gadget(Xa):
    for _ in range(50):
        z = rand_omega(1, 0.28, BP)[0]
        Ys = rand_omega(600, BP, 1.0)
        far = ((Ys - z) ** 2).sum(1) >= T2
        Ys = Ys[far & (((Ys - z) ** 2).sum(1) <= 1)]
        if len(Ys) < 3: continue
        G = np.vstack([z[None], Ys[rng.choice(len(Ys), size=min(3, len(Ys)), replace=False)]])
        if ((G[:, None] - G[None]) ** 2).sum(-1).max() > 1: continue
        if ((G[:, None] - Xa[None]) ** 2).sum(-1).max() > 1: continue
        return G
    return None
X = np.array([p for p in P])
if START: X = np.vstack([X, np.load(START)[3:, :4]])
valid = evaluate(X, range(len(CH))); t0 = time.time(); stall = 0
print(f'start n {len(X)}: valid {valid.sum()}/{len(CH)}', flush=True)
for step in range(NSTEP):
    cands = []
    for _ in range(NC):
        g = gadget(X)
        if g is not None: cands.append(g)
    for _ in range(NC):
        y = rand_omega(1)[0]
        if ((X - y) ** 2).sum(1).max() <= 1: cands.append(y[None])
    vi = np.flatnonzero(valid)
    if len(vi) == 0: break
    best = (-1, None)
    for g in cands:
        sc = int((~evaluate(np.vstack([X, g]), vi)).sum())
        if sc > best[0]: best = (sc, g)
    if best[0] <= 0:
        stall += 1
        if stall >= 15: break
        if best[1] is not None and rng.random() < 0.5: X = np.vstack([X, best[1]])      # drift: add anyway
        continue
    stall = 0; X = np.vstack([X, best[1]]); valid[vi] = evaluate(X, vi)
    print(f'step {step}: n {len(X)}, valid {valid.sum()}/{len(CH)}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if valid.sum() == 0: break
np.save(OUT, X)
valid = evaluate(X, range(len(CH)))
print(f'FINAL n {len(X)}: valid {valid.sum()}/{len(CH)} (full re-evaluation); diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.6f}', flush=True)
