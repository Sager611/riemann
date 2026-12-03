"""c15_nc.py - does C15* (= three Π-poles at 0/120/240° + nine crowns + contacts) block NC(β) for every β?  (open3b, falsification of
Conjecture NC).  For the pole y_0 (Π-angle 0) the WITNESSED directions (in the normal cone of y_0 in EVERY crux body containing C15*):
ŷ_0 (circumsphere point), the three crown directions y_0 − c_{0k} and the two pole directions y_0 − y_{120}, y_0 − y_{240}.  Misfit of their
spherical hull at β (every O_k(β) misses some hull point) on a fine β grid; C15* is invariant under the Π-rotation by 120°, so the body's
blocked set is B_0 ∪ (B_0 + 120) ∪ (B_0 + 240).  Hull points = vertices + random convex combinations (normalised).  Usage: c15_nc.py NH STEP"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NH, STEP = int(sys.argv[1]), float(sys.argv[2]); rng = np.random.default_rng(5)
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
def slacks(U, beta_deg):
    pn = make_pn(frame(0.0, np.radians(beta_deg)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(U, k), 0, 1))) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))); sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang); return sl
X = np.load('Borsuk/agents/open3b/out/p3c.npy'); y = X[3]
D = np.sqrt(c3b.dist2(X)); part = np.flatnonzero(np.abs(D[3] - 1) < 1e-9); print('partners of pole 0 (indices):', part.tolist(), flush=True)
Wv = np.vstack([y / np.linalg.norm(y)] + [y - X[j] for j in part]); Wv /= np.linalg.norm(Wv, axis=1, keepdims=True)
names = ['ŷ'] + [f'x{j}' for j in part]
lam = rng.dirichlet(np.ones(len(Wv)) * 0.3, size=NH); H = lam @ Wv; H /= np.linalg.norm(H, axis=1, keepdims=True)
Hall = np.vstack([Wv, H])
def blocked(U, step):
    out = []
    for b in np.arange(0, 360, step):
        sl = slacks(U, b); out.append(bool(np.all((sl <= 0).any(0))))
    return np.array(out)
grid = np.arange(0, 360, STEP)
Bv = blocked(Wv, STEP); Bh = blocked(Hall, STEP)
def union3(B):
    n = len(B); s = int(round(120 / STEP)); return B | np.roll(B, s) | np.roll(B, 2 * s)
for nm, B in [('vertices only', Bv), ('hull (vertices + %d samples)' % NH, Bh)]:
    U3 = union3(B)
    gaps = grid[~U3]
    print(f'{nm}: pole-0 blocked fraction {B.mean():.4f}; C15* blocked fraction {U3.mean():.4f}; unblocked β: {np.round(gaps, 2).tolist()[:60]}', flush=True)
# which vertices witness, at the unblocked edges
for b in [55, 56, 56.5, 57, 60, 63, 63.5, 64, 64.5, 65]:
    sl = slacks(Wv, b); print(f'  β {b:5.1f}: per k, witnesses (vertex names with slack<=0): ' + '; '.join(f'k{k+1}: ' + ','.join(names[i] for i in np.flatnonzero(sl[:, k] <= 0)) for k in range(5)), flush=True)
