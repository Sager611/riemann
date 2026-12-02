"""nc_adv2.py - adversary for NC(β) with SMALL witnesses (open3b N5b).  A point y with partners y − a, y − b (|a| = |b| = 1, a, b in
the lens L(y)) has, in every crux body containing them, a cell N(y) ⊇ hull{a, b} (+ ŷ if |y| = R); the cell misfits NC(β) if no O_k(β)
contains all witness directions (mask test: S_β(a) ∩ S_β(b) [∩ S_β(ŷ)] = ∅ — sufficient for misfit since O_k ⊇ hull would contain them).
Pool: lens samples of the misfit-capable y from nc_lens.py.  Greedy cover of the β-grid by compatible units {y, y − a, y − b}
(all pairwise distances <= 1, with the contacts and earlier units).  Usage: nc_adv2.py NPAIR NB SEED [SPHERE_ONLY]"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NPAIR, NB, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); SPH = len(sys.argv) > 4 and sys.argv[4] == '1'
rng = np.random.default_rng(seed); R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R
EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def make_pn(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; best = np.zeros(len(X)); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; Pp = lam @ Gs; Rr = X - Pp
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(Pp[ok], axis=1); done |= ok
        return best
    return pn
Y = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy'); mis = np.load('Borsuk/agents/open3b/out/nc_lens_mis.npy')
keep = mis.any(1) & ((np.abs(np.linalg.norm(Y, axis=1) - R) < 1e-3) if SPH else True)
Y = Y[keep]; print('pool y', len(Y), flush=True)
def lens(y, n):
    D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(300 * n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; return U[np.all(U @ A.T >= b - 1e-12, 1)][:n]
L = [lens(y, 60) for y in Y]
allu = np.vstack(L + [Y / np.linalg.norm(Y, axis=1, keepdims=True)]); off = np.cumsum([0] + [len(l) for l in L])
MASK = np.zeros((len(allu), NB), np.uint8)
capang = np.degrees(np.arccos(np.clip(allu @ PH.T, -1, 1)))
for bb in range(NB):
    pn = make_pn(frame(0.0, 2 * np.pi * bb / NB))
    inO = np.stack([pn(allu, k) > np.cos(np.radians(EPS)) for k in range(5)], 1); inO[:, :3] |= capang < 65.9
    MASK[:, bb] = (inO * (1 << np.arange(5))).sum(1)
nyhat = off[-1]
units = []                                    # (y index, a, b, blocked beta bool array)
for i, y in enumerate(Y):
    Li = L[i]
    if len(Li) < 2: continue
    sph = abs(np.linalg.norm(y) - R) < 1e-3
    idx = rng.integers(0, len(Li), size=(NPAIR, 2)); idx = idx[idx[:, 0] != idx[:, 1]]
    ma = MASK[off[i] + idx[:, 0]]; mb = MASK[off[i] + idx[:, 1]]
    m = ma & mb
    if sph: m = m & MASK[nyhat + i][None]
    blk = m == 0                                                # (pairs, NB)
    best = np.argsort(-blk.sum(1))[:3]
    for t in best:
        if blk[t].any(): units.append((i, Li[idx[t, 0]], Li[idx[t, 1]], blk[t]))
print('units with some blocked β', len(units), '; max β-fraction of one unit', max(u[3].mean() for u in units) if units else 0, flush=True)
# pairwise compatibility of units vs. the angular distance of their blocked beta-sets
import itertools as _it
U3 = [np.vstack([Y[u[0]], Y[u[0]] - u[1], Y[u[0]] - u[2]]) for u in units]
cen = []
for u in units:
    bset = np.flatnonzero(u[3]) * 360.0 / NB; z = np.exp(1j * np.radians(bset)).mean(); cen.append(np.degrees(np.angle(z)) % 360)
cen = np.array(cen); nu = len(units); sel = rng.choice(nu, size=min(nu, 400), replace=False)
okp = []; dang = []
for a_, b_ in _it.combinations(sel, 2):
    Z = np.vstack([U3[a_], U3[b_]])
    comp = c3b.dist2(Z).max() <= 1 + 1e-9
    d = abs((cen[a_] - cen[b_] + 180) % 360 - 180); okp.append(comp); dang.append(d)
okp = np.array(okp); dang = np.array(dang)
for lo, hi in [(0, 30), (30, 60), (60, 90), (90, 120), (120, 150), (150, 180)]:
    m = (dang >= lo) & (dang < hi)
    if m.any(): print(f'  blocked-β centres {lo:3d}-{hi:3d} deg apart: {m.sum():6d} unit pairs, compatible fraction {okp[m].mean():.3f}', flush=True)
X = P.copy(); covered = np.zeros(NB, bool); chosen = 0
while True:
    gains = np.array([(u[3] & ~covered).sum() for u in units]); order = np.argsort(-gains); added = False
    for t in order[:2000]:
        if gains[t] == 0: break
        i, a, b, blk = units[t]; y = Y[i]; Z = np.vstack([y, y - a, y - b])
        if c3b.dist2(Z, X).max() <= 1 + 1e-9 and c3b.dist2(Z).max() <= 1 + 1e-9 and np.all(np.sum((Z - P[:, None]) ** 2, -1) <= 1 + 1e-9):
            X = np.vstack([X, Z]); covered |= blk; chosen += 1; added = True; break
    if not added: break
print(f'final: {chosen} compatible units, covered β-fraction {covered.mean():.3f}, |X| {len(X)}', flush=True)
np.save(f'Borsuk/agents/open3b/out/nc_adv2_X_s{seed}.npy', X)
