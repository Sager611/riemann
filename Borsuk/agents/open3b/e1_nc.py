"""e1_nc.py - does the rotated-Reuleaux crux body K_E1 (normal4 SINGULAR.md §6; Π-rotation invariant) fit the contact-anchored normal
cover NC(β) (normal4 STRUCTURE.md Prop. NC = my symmetric frame α = 0 in normal space)?  (open3b)
Cells of K_E1 in my coordinates (contacts at 90/210/330° in W = (x1, x2), Π = (x3, x4)): N(p0) = cap(e2, 30°); star points
s = (w2, -R/2, w3, w4)·…, cells = arcs {(cos φ ŵ2, -sin φ, cos φ ŵ3, cos φ ŵ4) : 0 <= φ <= 60°}, ŵ ∈ S² (the 2-sphere S); all other cells
are points.  K_E1 is invariant under Π-rotations, so it fits NC(β) for one β iff for all β.
Tests per arc: (a) NC: some k with the arc inside O_k = N°_eps(T_k) ∪ cap°(p̂_k, 65.9°) (k <= 2), N°_eps(T_k) (k = 3, 4), eps = 24.0948°;
(b) U: some k with the arc inside U_k = {d(x, T_k) < d(-x, T_k)} (no caps);  (c) same with a Haar-random frame (U only).
Usage: e1_nc.py NW NPHI"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
NW, NPHI = int(sys.argv[1]), int(sys.argv[2]); R = 1 / np.sqrt(3)
EPS = np.arccos(np.sqrt(5 / 6)); BETA = np.radians(65.9)
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]       # contact directions
def make_proj(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]           # T_k = argmax <u, V_k> = cone(-V_m, m != k)
    SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; N = len(X); best = np.zeros(N); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; P = lam @ Gs; Rr = X - P
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(P[ok], axis=1); done |= ok
        return best
    return pn
def arcs(NW):
    k = np.arange(NW) + 0.5; z = 1 - 2 * k / NW; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - z * z)
    W = np.c_[rr * np.cos(ph), rr * np.sin(ph), z]                                   # ŵ = (ŵ2, ŵ3, ŵ4)
    phi = np.radians(np.linspace(0, 60, NPHI))
    A = np.zeros((NW, NPHI, 4))
    A[:, :, 0] = np.cos(phi)[None] * W[:, 0:1]; A[:, :, 1] = -np.sin(phi)[None]; A[:, :, 2] = np.cos(phi)[None] * W[:, 1:2]; A[:, :, 3] = np.cos(phi)[None] * W[:, 2:3]
    return W, A
W, A = arcs(NW); flat = A.reshape(-1, 4)
def test(V, caps):
    pn = make_proj(V)
    inN = np.stack([pn(flat, k) > np.cos(EPS) for k in range(5)], 1).reshape(NW, NPHI, 5)
    inU = np.stack([pn(flat, k) > pn(-flat, k) + 1e-12 for k in range(5)], 1).reshape(NW, NPHI, 5)
    if caps:
        for k in range(3): inN[:, :, k] |= (A @ PH[k]) > np.cos(BETA)
    fitN = np.any(np.all(inN, 1), 1); fitU = np.any(np.all(inU, 1), 1)
    return fitN, fitU
fitN, fitU = test(frame(0.0, 0.0), True)
cap0 = np.all(np.stack([(np.array([0, 1, 0, 0.0]) @ np.array([0, 1, 0, 0.0])) > 0]), 0)
print(f'K_E1 star arcs (NW = {NW} directions ŵ, {NPHI} points per arc): NC(β=0) fits {fitN.mean():.4f}; U with the NC frame fits {fitU.mean():.4f}')
bad = W[~fitN]
if len(bad): print('  NC misfit ŵ examples (ŵ2, ŵ3, ŵ4):', np.round(bad[:6], 3).tolist())
rng = np.random.default_rng(1); okH = []
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NH = int(sys.argv[3]) if len(sys.argv) > 3 else 0
for t in range(NH):
    M = rng.normal(size=(4, 4)); Q, Rm = np.linalg.qr(M); Q = Q * np.sign(np.diag(Rm))
    fN, fU = test(V5 @ Q.T, False); okH.append(fU.all())
if NH: print(f'Haar frames (U-rule, no caps): fraction of rotations fitting ALL star arcs: {np.mean(okH):.3f}  (normal4: 84 %)')
