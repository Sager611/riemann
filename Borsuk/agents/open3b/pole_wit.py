"""pole_wit.py - which lens directions of a Π-pole y = (0, R e(0)) make it misfit NC(β) at relative angle γ (open3b).  For each γ and each k,
the lens points outside O_k(β): their count fraction and the one closest to ŷ (angle from ŷ, W-part direction angle relative to the
contacts, Π-rotation angle).  Also: the pessimistic pole cell of C15* (= P3C) at fine β.  Usage: pole_wit.py NS"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NS = int(sys.argv[1]); rng = np.random.default_rng(3)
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
y = np.r_[0, 0, R, 0]; yh = y / R
def cell(extra):
    D = y[None] - P; A = np.vstack([y[None], D] + ([y[None] - extra] if len(extra) else [])); 
    b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2] if not len(extra) else np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2, np.sum((y[None] - extra) ** 2, 1) / 2]
    U = rng.normal(size=(60 * NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); U = U[U @ yh >= np.cos(np.radians(31))]
    return U[np.all(U @ A.T >= b - 1e-12, 1)][:NS]
L = cell(np.zeros((0, 4)))
X = np.load('Borsuk/agents/open3b/out/p3c.npy'); Cp = cell(X[4:])            # pessimistic cell of the pole at Π-angle 0 in C15*
print('lens points', len(L), ' C15* pessimistic pole cell points', len(Cp), flush=True)
def desc(u):
    a = np.degrees(np.arccos(np.clip(u @ yh, -1, 1))); w = u[:2]; wa = np.degrees(np.arctan2(w[1], w[0])) if np.linalg.norm(w) > 1e-9 else np.nan
    return f'{a:4.1f}° from ŷ, |u_W| {np.linalg.norm(w):.2f} at W-angle {wa:6.1f}, Π-rot {np.degrees(np.arctan2(u[3], u[2])):6.1f}'
for g in [0, 5, 15, 30, 45, 55, 60, 180]:
    for nm, U in [('lens', L), ('C15*', Cp)]:
        sl = slacks(U, g); out = sl <= 0; mis = out.any(0).all()
        line = f'γ {g:3d} {nm:5s} misfit {mis}: '
        for k in range(5):
            if out[:, k].any():
                ang = np.degrees(np.arccos(np.clip(U[out[:, k]] @ yh, -1, 1))); j = np.flatnonzero(out[:, k])[np.argmin(ang)]
                line += f'| k{k+1}: {out[:, k].mean():.2f} nearest {desc(U[j])} '
            else: line += f'| k{k+1}: fits '
        print(line, flush=True)
mis_fine = [ (slacks(Cp, b) <= 0).any(0).all() for b in np.arange(0, 360, 1.0)]
print('C15* pole cell misfit β (1° grid):', np.flatnonzero(mis_fine).tolist(), flush=True)
mis_fine = [ (slacks(L, b) <= 0).any(0).all() for b in np.arange(0, 360, 1.0)]
print('pole LENS misfit β (1° grid):', np.flatnonzero(mis_fine).tolist(), flush=True)
