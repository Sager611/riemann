"""nc_tri.py - can three Π-rotated copies (0°, 120°, 240°) of a misfit-capable point carry big cells in ONE crux set? (open3b N5c)
For the top misfit-capable y (nc_lens pool): its lens samples; full lens stars of the three copies: compatibility; then greedy pruning:
keep the largest subsets of partner directions (shared pattern, Π-rotated) for which the three stars are mutually compatible, and the
blocked β-range of each pruned cell (witness mask test over its kept directions + ŷ).  Usage: nc_tri.py TOP NB"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
TOP, NB = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(3); R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R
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
PNS = [make_pn(frame(0.0, 2 * np.pi * bb / NB)) for bb in range(NB)]
def masks(U):
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))); M = np.zeros((len(U), NB), np.uint8)
    for bb in range(NB):
        inO = np.stack([PNS[bb](U, k) > np.cos(np.radians(EPS)) for k in range(5)], 1); inO[:, :3] |= capang < 65.9
        M[:, bb] = (inO * (1 << np.arange(5))).sum(1)
    return M
def blocked(M):                                   # misfit: no O_k contains all rows (rows = hull samples)
    acc = np.full(NB, 31, np.uint8)
    for row in M: acc &= row
    return acc == 0
def hull(G, n=300):                               # generators + random normalised convex combinations (spherical hull samples)
    if len(G) < 2: return G
    W = rng.dirichlet(np.ones(len(G)) * 0.3, size=n); H = W @ G; H /= np.linalg.norm(H, axis=1, keepdims=True)
    return np.vstack([G, H])
def lens(y, n):
    D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(400 * n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; return U[np.all(U @ A.T >= b - 1e-12, 1)][:n]
def rot(t):
    M = np.eye(4); c, s = np.cos(t), np.sin(t); M[2:, 2:] = [[c, -s], [s, c]]; return M
Y = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy'); mis = np.load('Borsuk/agents/open3b/out/nc_lens_mis.npy')
for y in Y[np.argsort(-mis.sum(1))[:TOP]]:
    U = lens(y, 120); sph = abs(np.linalg.norm(y) - R) < 1e-3
    base = np.vstack([U, (y / np.linalg.norm(y))[None]]) if sph else U
    full = blocked(masks(hull(base)))
    copies = [rot(2 * np.pi * t / 3) for t in range(3)]
    def config(keep):
        pts = [P]
        for Mr in copies: pts.append(np.vstack([y @ Mr.T, (y[None] - U[keep]) @ Mr.T]))
        return np.vstack(pts)
    keep = np.ones(len(U), bool)
    while keep.any():
        Xc = config(keep); D2 = c3b.dist2(Xc)
        if D2.max() <= 1 + 1e-9: break
        # remove the kept direction involved in the most violations (partner rows of copy 0 map to the same index in all copies)
        nP = 3; viol = (D2 > 1 + 1e-9).sum(1); per = np.zeros(len(U))
        offs = nP
        for Mr in copies:
            idxs = np.flatnonzero(keep); per[idxs] += viol[offs + 1: offs + 1 + len(idxs)]; offs += 1 + len(idxs)
        per[~keep] = -1; keep[np.argmax(per)] = False
    kb = blocked(masks(hull(np.vstack([U[keep], (y / np.linalg.norm(y))[None]]) if sph else U[keep])))
    tot = np.zeros(NB, bool)
    for t in range(3): tot |= np.roll(kb, int(round(t * NB / 3)))
    print(f'|y| {np.linalg.norm(y):.4f}: full lens blocks {full.mean():.3f} of β; compatible triple keeps {keep.sum()}/{len(U)} directions, '
          f'each copy then blocks {kb.mean():.3f}; three copies together {tot.mean():.3f}', flush=True)
