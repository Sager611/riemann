"""rj_adv.py - adversary for the Reuleaux-join rule RJ(alpha; psi0, th4, th5) (open3b).
RJ: non-far points (join angle psi < psi0) -> contact class of their W-sector; far points by b-angle beta - alpha:
[0, th4) -> class 3, [th4, th4+th5) -> class 4, rest -> contact class of W-sector.
Adversary: grow an admissible X (diam <= 1, inside Omega_3) greedily maximising min over alpha of the worst
monochromatic distance.  Usage: rj_adv.py psi0 th4 th5 NADD SEED [flex]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
psi0, th4, th5, NADD, seed = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
TT = float(sys.argv[6]) if len(sys.argv) > 6 else 0.97
rng = np.random.default_rng(seed)
AL = np.arange(0, 360, 5.0)
CEN = np.array([90.0, 210.0, 330.0])
def feats(X):
    a = X[:, :2]; b = X[:, 2:]; na = np.linalg.norm(a, axis=1); nb = np.linalg.norm(b, axis=1)
    psi = np.degrees(np.arctan2(nb, na)); om = np.degrees(np.arctan2(a[:, 1], a[:, 0])); be = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    ws = np.argmin(np.abs(((om[:, None] - CEN[None]) + 180) % 360 - 180), 1)
    return psi, ws, be
def classes(X, ncontact=3):
    psi, ws, be = feats(X)
    Cl = np.repeat(ws[:, None], len(AL), 1)
    rel = (be[:, None] - AL[None]) % 360
    far = (psi >= psi0)[:, None]
    Cl = np.where(far & (rel < th4), 3, Cl); Cl = np.where(far & (rel >= th4) & (rel < th4 + th5), 4, Cl)
    Cl[:ncontact] = np.array([0, 1, 2])[:, None]
    return Cl
def worst_per_alpha(X, Cl):
    D = np.sqrt(c3b.dist2(X)); W = np.zeros(len(AL))
    for k in range(len(AL)):
        same = Cl[:, k][:, None] == Cl[:, k][None]
        W[k] = np.max(np.where(same, D, 0))
    return W, D
def sample_cands(X, n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    r = c3b.R * np.where(rng.uniform(size=n) < 0.4, 1.0, rng.uniform(0, 1, n) ** 0.25)
    Z = d * r[:, None]
    # partner-sphere candidates: z = x + u for random x in X, |u| = 1
    m = n // 2; xi = rng.integers(len(X), size=m); u = rng.normal(size=(m, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    Z = np.vstack([Z, X[xi] + u])
    ok = (np.sum(Z * Z, 1) <= 1 / 3 + 1e-12) & np.all(c3b.dist2(Z, X) <= 1 + 1e-12, 1)
    return Z[ok]
X = c3b.P.copy()
for step in range(NADD):
    Cl = classes(X); W, D = worst_per_alpha(X, Cl)
    Z = sample_cands(X, 20000)
    if len(Z) == 0: print('no candidates'); break
    Clz = classes(np.vstack([c3b.P, Z]))[3:]          # classes of candidates (contacts placeholder)
    Dz = np.sqrt(c3b.dist2(Z, X))
    # new worst per alpha for each candidate
    best = (-1, None)
    for s in range(0, len(Z), 2000):
        Zc = Clz[s:s + 2000]; Dc = Dz[s:s + 2000]
        same = (Zc[:, None, :] == Cl[None, :, :])     # (m, n, A)
        mx = np.max(np.where(same, Dc[:, :, None], 0), 1)  # (m, A)
        nw = np.maximum(mx, W[None]); sc = np.sum(nw >= TT, 1) + 0.01 * np.sum(np.minimum(nw, TT), 1)
        k = int(np.argmax(sc))
        if sc[k] > best[0]: best = (sc[k], s + k)
    X = np.vstack([X, Z[best[1]]])
    if step % 10 == 0 or step == NADD - 1:
        print(f'step {step} n {len(X)} score {best[0]:.2f} blocked {int(np.sum(W >= TT))}/{len(AL)} min worst {W.min():.4f}', flush=True)
np.save(f'Borsuk/agents/open3b/out/rjadv_{psi0:.0f}_{th4:.0f}_{th5:.0f}_s{seed}.npy', X)
Cl = classes(X); W, D = worst_per_alpha(X, Cl); print('final min over alpha of worst', W.min(), 'admissible', c3b.admissible(X, 1e-9))

