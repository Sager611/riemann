"""nc_star.py - general-rotation NORMAL simplex covers NS(Q) (O_k = N°_eps*(T_k(Q)), no caps) on the CONTACT-STAR body, the extremal
structure of the position-space union bound (E_1 ≈ 0.40) (open3b).  Witnessed cells of X_0 = contacts ∪ Σ_0 (Σ_0 = 120°-sphere of p_0 on
the circumsphere, centre −p_0/2, radius 1/2): N(p_0) ⊇ cap(p̂_0, 30°) (ŷ = p̂_0 and the directions p_0 − y, y ∈ Σ_0); for y ∈ Σ_0,
N(y) ⊇ the 60° arc from y − p_0 through ŷ to y − y' (y' = −p_0 − y, the antipode on Σ_0).  P_good(Q) = all witnessed cells fit some
N°_eps*(T_k(Q)).  Compared with the position-space central fan on the same set (fails iff a closed cell holds a diametral pair).
Usage: nc_star.py NY NQ"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NY, NQ = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(17)
R = 1 / np.sqrt(3); P = c3b.P[:3]; EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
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
p0 = P[0]; c0 = -p0 / 2
# orthonormal basis of p0-perp
B = np.linalg.svd(np.vstack([p0, rng.normal(size=(3, 4))]))[2]; E3 = B[1:4] if abs(B[0] @ p0) > 0.99 * np.linalg.norm(p0) else None
Q_, _ = np.linalg.qr(np.c_[p0, rng.normal(size=(4, 3))]); E3 = Q_[:, 1:].T
S = rng.normal(size=(NY, 3)); S /= np.linalg.norm(S, axis=1, keepdims=True); Y = c0 + 0.5 * (S @ E3)
if np.abs(np.linalg.norm(Y, axis=1) - R).max() > 1e-12 or np.abs(np.linalg.norm(Y - p0, axis=1) - 1).max() > 1e-12: raise SystemExit('star construction')
arcs = []
for y in Y:
    a = y - p0; b = y - (-p0 - y); a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    t = np.linspace(0, 1, 13)[:, None]; A = (1 - t) * a + t * b; arcs.append(A / np.linalg.norm(A, axis=1, keepdims=True))
cap = np.vstack([p0 / R, np.array([(p0 - y) for y in Y[:400]])]); cap /= np.linalg.norm(cap, axis=1, keepdims=True)
cells = [cap] + arcs; allp = np.vstack(cells); ix = np.repeat(np.arange(len(cells)), [len(C) for C in cells])
V0 = frame(0.0, 0.0)
def haar():
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
good_n = 0; good_cap = 0; good_arcs = 0; good_pos = 0; n_ad = 0; good_arcs_ad = 0; good_pos_ad = 0
Xpos = np.vstack([P, Y]); Dp = np.sqrt(c3b.dist2(Xpos)); I, J = np.nonzero(np.triu(Dp >= 1 - 1e-9, 1))
for q in range(NQ):
    Q = haar(); V = V0 @ Q.T; pn = make_pn(V)
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)
    cs = np.full((len(cells), 5), np.inf); np.minimum.at(cs, ix, sl); fit = cs.max(1) > 0
    good_n += fit.all(); good_cap += fit[0]; good_arcs += fit[1:].all()
    if fit[0]: n_ad += 1; good_arcs_ad += fit[1:].all()
    # position central fan: closed cells (ties within 1e-9) holding a diametral pair
    G = Xpos / np.linalg.norm(Xpos, axis=1, keepdims=True) @ V.T; M = G.max(1, keepdims=True); inc = G >= M - 1e-9
    bad = np.any(inc[I] & inc[J]); good_pos += (not bad)
    if fit[0]: good_pos_ad += (not bad)
print(f'  conditioned on the contact cap fitting (contact-adapted frames, {n_ad}): arcs fit {good_arcs_ad / max(n_ad,1):.3f}; position fan good {good_pos_ad / max(n_ad,1):.3f}', flush=True)
print(f'contact star ({NY} star points, {NQ} Haar frames): NORMAL cover NS(Q) all cells fit: {good_n / NQ:.3f} (p_0 cap fits {good_cap / NQ:.3f}, '
      f'all 60° arcs fit {good_arcs / NQ:.3f});  POSITION central fan no captured diametral pair: {good_pos / NQ:.3f}', flush=True)
