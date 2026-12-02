"""nc_poles.py - three Π-POLES y_j = (0, s e(φ_j)) (φ_j = 0, 120, 240 deg), each with a big cell (lens samples), mutually compatible
after greedy pruning; blocked β by the union (hull-sampled cells, NC test).  Also two poles (0, 120) and single poles.  (open3b N5d)
Usage: nc_poles.py S NLENS NB"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
S, NL, NB = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(4)
R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R; EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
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
def blocked(G):
    if len(G) >= 2:
        W = rng.dirichlet(np.ones(len(G)) * 0.3, size=300); H = W @ G; H /= np.linalg.norm(H, axis=1, keepdims=True); G = np.vstack([G, H])
    capang = np.degrees(np.arccos(np.clip(G @ PH.T, -1, 1))); out = np.zeros(NB, bool)
    for bb in range(NB):
        inO = np.stack([PNS[bb](G, k) > np.cos(np.radians(EPS)) for k in range(5)], 1); inO[:, :3] |= (capang < 65.9)[:, :, None].any(2)[:, None] if False else inO[:, :3] | (capang < 65.9)
        out[bb] = not inO.all(0).any()
    return out
def lens(y, n):
    D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(500 * n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; return U[np.all(U @ A.T >= b - 1e-12, 1)][:n]
def pole(phi): return np.array([0, 0, S * np.cos(np.radians(phi)), S * np.sin(np.radians(phi))])
for phis in ([0], [0, 120], [0, 120, 240], [0, 180], [0, 90, 180, 270]):
    Ys = [pole(p) for p in phis]
    if any(np.any(np.sum((y - P) ** 2, 1) > 1) for y in Ys): print(phis, 'pole outside Omega_3'); continue
    if c3b.dist2(np.array(Ys)).max() > 1 + 1e-9: print(phis, f'poles pairwise > 1 apart (s = {S})'); continue
    Us = [lens(y, NL) for y in Ys]; keep = [np.ones(len(U), bool) for U in Us]
    while True:
        pts = [P] + [np.vstack([Ys[j], Ys[j] - Us[j][keep[j]]]) for j in range(len(Ys))]
        X = np.vstack(pts); D2 = c3b.dist2(X)
        if D2.max() <= 1 + 1e-9: break
        viol = (D2 > 1 + 1e-9).sum(1); off = 3; best = (-1, None)
        for j in range(len(Ys)):
            idx = np.flatnonzero(keep[j]); v = viol[off + 1: off + 1 + len(idx)]
            if len(v) and v.max() > best[0]: best = (v.max(), (j, idx[np.argmax(v)]))
            off += 1 + len(idx)
        if best[1] is None: break
        keep[best[1][0]][best[1][1]] = False
    tot = np.zeros(NB, bool); per = []
    for j, y in enumerate(Ys):
        G = np.vstack([Us[j][keep[j]], (y / np.linalg.norm(y))[None]]) if abs(np.linalg.norm(y) - R) < 1e-9 else Us[j][keep[j]]
        bj = blocked(G) if len(G) else np.zeros(NB, bool); per.append(f'{keep[j].sum()}/{len(Us[j])} kept, blocks {bj.mean():.3f}'); tot |= bj
    print(f'poles at {phis} (|b| = {S}): ' + '; '.join(per) + f' => union blocks {tot.mean():.3f} of β', flush=True)
