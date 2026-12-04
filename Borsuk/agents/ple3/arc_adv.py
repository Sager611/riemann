r"""arc_adv.py - (NUMERICAL) adversary against the ARC rule on a row configuration.  ARC(alpha): conflicted patch points Q (a T-far patch
partner sharing a closed W-Voronoi cell) coloured by b-angle arcs [alpha-60, alpha+60) own, [alpha+60, alpha+180) 3, [alpha+180, alpha+300) 4;
other patch points own colour; exterior frozen Voronoi.  Score = #valid alpha (0.5 deg grid over 360).  Greedy: each step adds the admissible
compatible point (pool + SLSQP partner/pair gadgets) that minimises the score (tie: maximise #short Q-edges and #short free pairs).
usage: arc_adv.py r A B STEPS SEED [POOL]"""
import sys, os, math, time; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3]); STEPS = int(sys.argv[4]); SEED = int(sys.argv[5])
NPOOL = int(sys.argv[6]) if len(sys.argv) > 6 else 3000
T2 = 0.998001; beta = 0.25; rng = np.random.default_rng(SEED); R = math.sqrt(r)
ang = np.radians([90, 90 + A, 90 + A + B]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
GRID = np.arange(0, 360, 0.5)
OUT = os.path.join(os.path.dirname(__file__), 'out'); os.makedirs(OUT, exist_ok=True)
def cells(U, tol=1e-9):
    d = ((U[:, None, :] - P[None]) ** 2).sum(2); return d <= d.min(1, keepdims=True) + tol
def evaluate(X):
    n = len(X); U = X[:, :2]; bn2 = (X[:, 2:] ** 2).sum(1); patch = bn2 > beta ** 2; patch[:3] = False
    C = cells(U); C[:3] = np.eye(3, dtype=bool)
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = D2 >= T2 - 1e-12; np.fill_diagonal(far, False)
    same = (C[:, None, :] & C[None, :, :]).any(2)
    pp = patch[:, None] & patch[None, :]
    Qm = (far & same & pp).any(1)
    phi = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    I, J = np.nonzero(np.triu(far & pp & Qm[:, None] & Qm[None, :], 1))
    valid = np.ones(len(GRID), bool)
    nshort = 0
    for i, j in zip(I, J):
        d = abs(phi[i] - phi[j]) % 360; d = min(d, 360 - d)
        if d >= 120: continue
        nshort += 1
        for off, need_same in ((-60, True), (60, False), (180, False)):
            if need_same and not same[i, j]: continue
            ri = (phi[i] - GRID - off) % 360; rj = (phi[j] - GRID - off) % 360
            valid &= ~((ri < 120) & (rj < 120))
    # potential: blocked measure of short far patch pairs, weighted by how many endpoints are conflicted
    I2, J2 = np.nonzero(np.triu(far & pp, 1)); pot = 0.0
    for i, j in zip(I2, J2):
        d = abs(phi[i] - phi[j]) % 360; d = min(d, 360 - d)
        if d < 120: pot += (120 - d) * (1.0 if (Qm[i] and Qm[j]) else (0.3 if (Qm[i] or Qm[j]) else 0.1))
    return int(valid.sum()), nshort, pot, Qm
def in_omega(Z): return ((Z ** 2).sum(1) <= r) & (((Z[:, None] - P4[None]) ** 2).sum(-1) <= 1).all(1)
def pool(X, n):
    out = []
    for _ in range(30):
        d = rng.normal(size=(6 * n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
        rad = R * np.where(rng.random(6 * n) < 0.6, 1.0, rng.uniform(0.6, 1, 6 * n))
        Z = d * rad[:, None]; Z = Z[in_omega(Z)]
        Z = Z[(((Z[:, None] - X[None]) ** 2).sum(-1) <= 1).all(1)]
        out.append(Z)
        if sum(len(o) for o in out) >= n: break
    Z = np.vstack(out)[:n]
    return Z
def partner(X, i):
    """SLSQP: a patch point sharing x_i's closed cell, T-far from x_i, compatible with X; maximise distance to x_i minus slack"""
    x = X[i]; k = int(np.argmin(((x[:2] - P) ** 2).sum(1)))
    def cons(z):
        u = z[:2]; dk = ((u - P[k]) ** 2).sum()
        return np.r_[r - z @ z, 1 - ((z[None] - P4) ** 2).sum(1), z[2:] @ z[2:] - beta ** 2 - 1e-6,
                     [((u - P[j]) ** 2).sum() - dk for j in range(3) if j != k], ((z - x) ** 2).sum() - T2 - 1e-9, 1 - ((X - z) ** 2).sum(1)]
    best = None
    for t in range(4):
        b = -x[2:] / max(1e-9, np.linalg.norm(x[2:])); b = b + rng.normal(scale=0.4, size=2); b /= np.linalg.norm(b)
        z0 = np.r_[P[k] * rng.uniform(0, 0.5), b * rng.uniform(0.3, R)]
        o = minimize(lambda z: -((z - x) ** 2).sum() + 0.0 * z[0], z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 300})
        if cons(o.x).min() >= -1e-10: return o.x
    return best
def shortpair(X, i):
    """SLSQP: a patch point z T-far from x_i with the smallest b-angle to x_i, compatible with X"""
    x = X[i]; bx = x[2:] / max(1e-9, np.linalg.norm(x[2:]))
    def cons(z):
        return np.r_[r - z @ z, 1 - ((z[None] - P4) ** 2).sum(1), z[2:] @ z[2:] - beta ** 2 - 1e-6, ((z - x) ** 2).sum() - T2 - 1e-9, 1 - ((X - z) ** 2).sum(1)]
    for t in range(4):
        th = rng.uniform(-1.5, 1.5); c, s = math.cos(th), math.sin(th); b = np.array([c * bx[0] - s * bx[1], s * bx[0] + c * bx[1]])
        z0 = np.r_[-x[:2] / max(1e-9, np.linalg.norm(x[:2])) * rng.uniform(0.3, 0.5), b * rng.uniform(0.25, 0.4)]
        o = minimize(lambda z: -(z[2:] @ bx) / math.sqrt(z[2:] @ z[2:] + 1e-12), z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 300})
        if cons(o.x).min() >= -1e-10: return o.x
    return None
def pairgadget(X):
    """SLSQP: two new patch points x, y (different cells), T-far, compatible with X and each other, smallest b-angle; random orientation"""
    c, cp = rng.choice(3, size=2, replace=False)
    th = rng.uniform(0, 2 * np.pi); e = np.array([math.cos(th), math.sin(th)])
    def cons(v):
        x, y = v[:4], v[4:]; out = []
        for z, k in ((x, c), (y, cp)):
            u = z[:2]; dk = ((u - P[k]) ** 2).sum()
            out += [r - z @ z, *(1 - ((z[None] - P4) ** 2).sum(1)), z[2:] @ z[2:] - beta ** 2 - 1e-6, *[((u - P[j]) ** 2).sum() - dk - 1e-7 for j in range(3) if j != k], *(1 - ((X - z) ** 2).sum(1))]
        out += [((x - y) ** 2).sum() - T2 - 1e-9, 1 - ((x - y) ** 2).sum()]
        return np.array(out)
    def obj(v):
        bx, by = v[2:4], v[6:8]
        return -(bx @ by) / math.sqrt((bx @ bx) * (by @ by) + 1e-18) - 0.01 * (bx @ e)
    for t in range(3):
        v0 = np.r_[P[c] * 0.8 + rng.normal(scale=0.05, size=2), e * 0.3, P[cp] * 0.8 + rng.normal(scale=0.05, size=2), e * 0.3]
        o = minimize(obj, v0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 400})
        if cons(o.x).min() >= -1e-10: return o.x[:4], o.x[4:]
    return None
X = P4.copy(); t0 = time.time()
NSEED = int(os.environ.get('NSEED', '30'))
while len(X) < 3 + NSEED:
    Z = pool(X, 50)
    Z = Z[(Z[:, 2:] ** 2).sum(1) > beta ** 2] if rng.random() < 0.8 else Z
    if len(Z) == 0: break
    X = np.vstack([X, Z[rng.integers(len(Z))]])
sc, ns, pot, Qm = evaluate(X)
print(f'r {r} A {A} B {B} seed {SEED}: start score {sc}', flush=True)
for step in range(STEPS):
    C = pool(X, NPOOL)
    # add partner gadgets for free endpoints of short far pairs
    n = len(X); U = X[:, :2]
    phi = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    extra = []
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = D2 >= T2 - 1e-12; np.fill_diagonal(far, False)
    patch = (X[:, 2:] ** 2).sum(1) > beta ** 2; patch[:3] = False
    I2, J2 = np.nonzero(np.triu(far & patch[:, None] & patch[None, :], 1))
    cand_idx = set()
    for i, j in zip(I2, J2):
        d = abs(phi[i] - phi[j]) % 360; d = min(d, 360 - d)
        if d < 120:
            if not Qm[i]: cand_idx.add(int(i))
            if not Qm[j]: cand_idx.add(int(j))
    for i in list(cand_idx)[:12]:
        z = partner(X, i)
        if z is not None: extra.append(z)
    pidx = np.flatnonzero(patch)
    for i in rng.choice(pidx, size=min(10, len(pidx)), replace=False) if len(pidx) else []:
        z = shortpair(X, int(i))
        if z is not None: extra.append(z)
    if extra: C = np.vstack([C, np.array(extra)])
    moves = [z[None] for z in C]
    for t in range(6):
        g = pairgadget(X)
        if g is not None: moves.append(np.array(g))
    best = (sc, -ns, -pot, None)
    for Mv in moves:
        if np.sqrt(((X[:, None] - Mv[None]) ** 2).sum(-1)).min() < 1e-3: continue
        Y = np.vstack([X, Mv]); s2, n2, p2, _ = evaluate(Y)
        key = (s2, -n2, -p2)
        if key < best[:3]: best = (s2, -n2, -p2, Mv)
    if step == 0: print(f'  debug: pool {len(C)} extra {len(extra)} patch {len(pidx)} start key {(sc, -ns, -pot)}', flush=True)
    if best[3] is None:
        print(f'step {step}: STALL (no improving point) n {len(X)} score {sc}', flush=True); break
    X = np.vstack([X, best[3]]); sc, ns, pot, Qm = evaluate(X)
    if step % 5 == 0 or sc == 0:
        print(f'step {step}: n {len(X)} score {sc}/{len(GRID)} short-Q {ns} pot {pot} |Q| {int(Qm.sum())} ({time.time()-t0:.0f}s)', flush=True)
    np.save(os.path.join(OUT, f'arcadv_r{r}_{A}_{B}_s{SEED}.npy'), X)
    if sc == 0: print('SCORE 0: ARC blocked for every alpha', flush=True); break
print(f'FINAL n {len(X)} score {sc}/{len(GRID)} short-Q {ns} |Q| {int(Qm.sum())}', flush=True)
