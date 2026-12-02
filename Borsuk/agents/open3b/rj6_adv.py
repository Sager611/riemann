"""rj6_adv.py - adversary for RJ6(alpha, sigma) (open3b).
RJ6: non-far points (psi < psi0) -> contact class of W-sector; far points by b-angle rel. alpha: [0,90)->3, [90,180)->4,
[180,240)->C_sigma0, [240,300)->C_sigma1, [300,360)->C_sigma2 (sigma a permutation of contacts).
Adversary grows admissible X maximising the number of blocked rules (alpha grid x 6 sigmas) at threshold TT.
Usage: rj6_adv.py psi0 NADD SEED TT [w4 w5]"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
psi0, NADD, seed, TT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
w4 = float(sys.argv[5]) if len(sys.argv) > 5 else 90.0; w5 = float(sys.argv[6]) if len(sys.argv) > 6 else 90.0
rng = np.random.default_rng(seed)
AL = np.arange(0, 360, 6.0); SIG = list(itertools.permutations(range(3)))
CEN = np.array([90.0, 210.0, 330.0])
def feats(X):
    a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])); be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    ws = np.argmin(np.abs(((om[:, None] - CEN[None]) + 180) % 360 - 180), 1)
    return psi, ws, be
def classes(X, contacts=True):
    psi, ws, be = feats(X); n = len(X)
    rel = (be[:, None] - AL[None]) % 360                     # (n, A)
    far = (psi >= psi0)[:, None]
    rest = 360 - w4 - w5; sub = np.minimum(((rel - w4 - w5) // (rest / 3)).astype(int), 2)
    out = np.zeros((n, len(AL), len(SIG)), int)
    for s, sg in enumerate(SIG):
        sgm = np.array(sg)
        Cl = np.repeat(ws[:, None], len(AL), 1)
        Cl = np.where(far & (rel >= w4 + w5), sgm[np.clip(sub, 0, 2)], Cl)
        Cl = np.where(far & (rel < w4), 3, Cl); Cl = np.where(far & (rel >= w4) & (rel < w4 + w5), 4, Cl)
        if contacts: Cl[:3] = np.array([0, 1, 2])[:, None]
        out[:, :, s] = Cl
    return out.reshape(n, -1)
def worst(X, Cl):
    D = np.sqrt(c3b.dist2(X)); W = np.zeros(Cl.shape[1])
    for k in range(Cl.shape[1]):
        same = Cl[:, k][:, None] == Cl[:, k][None]; W[k] = np.max(np.where(same, D, 0))
    return W
def sample_cands(X, n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.4, 1.0, rng.uniform(0, 1, n) ** 0.25)
    Z = d * r[:, None]
    m = n // 2; xi = rng.integers(len(X), size=m); u = rng.normal(size=(m, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u])
    ok = (np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)
    return Z[ok]
X = c3b.P.copy()
for step in range(NADD):
    Cl = classes(X); W = worst(X, Cl)
    Z = sample_cands(X, 12000)
    if len(Z) == 0: break
    Clz = classes(Z, contacts=False); Dz = np.sqrt(c3b.dist2(Z, X))
    best = (-1, None)
    for s in range(0, len(Z), 300):
        Zc = Clz[s:s + 300]; Dc = Dz[s:s + 300]
        same = (Zc[:, None, :] == Cl[None, :, :])
        mx = np.max(np.where(same, Dc[:, :, None], 0), 1)
        nw = np.maximum(mx, W[None]); sc = np.sum(nw >= TT, 1) + 0.01 * np.sum(np.minimum(nw, TT), 1) / Cl.shape[1]
        k = int(np.argmax(sc))
        if sc[k] > best[0]: best = (sc[k], s + k)
    X = np.vstack([X, Z[best[1]]])
    if step % 10 == 0 or step == NADD - 1:
        print(f'step {step} n {len(X)} blocked {int(np.sum(W >= TT))}/{Cl.shape[1]} min worst {W.min():.4f}', flush=True)
Cl = classes(X); W = worst(X, Cl)
np.save(f'Borsuk/agents/open3b/out/rj6adv_{psi0:.0f}_s{seed}.npy', X)
print('final blocked', int(np.sum(W >= TT)), '/', Cl.shape[1], 'min worst', W.min(), 'adm', c3b.admissible(X, 1e-9))

