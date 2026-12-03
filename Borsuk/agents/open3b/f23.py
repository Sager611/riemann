"""f23.py - the '2+3' normal cover family suggested by the best general frame for C15* (open3b, gap-1 step).
Frame F(k0, φ): free contact k0; two vertices in W at the W-angles of −p̂_k0 ± 52.24° (near the other two contacts), three vertices
V = (√(1/6)·... ) = (λ p̂_k0, μ e(φ + 120° j)), λ = 3^{-1}·2cos52.24° = 0.4082, μ = √(1 − λ²) (regular simplex).
Cover: O for the two W-vertices = N°_ε*(T) ∪ cap°(p̂_a, ρ_a) (ρ_a = 180 − ε* − D_a, D_a = max ∠(p̂_a, T)); the three Π-vertex sets
= N°_ε*(T) ∪ cap°(p̂_k0, ρ_0) (ρ_0 = 180 − ε* − D_0).  Antipodal-free by the same argument as Prop. NC (D computed from the extreme rays).
Tests with EXACT witnessed directions: C15* (15 cells) and the contact star at each contact (cap cell + 60° arcs, NA arcs); for each
k0 and φ (grid STEP): misfit depth of the body = max over its cells of min_k max_u (−slack).  Reports the fitting fraction of φ per k0.
Usage: f23.py STEP NA"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
STEP, NA = float(sys.argv[1]), int(sys.argv[2])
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
def frame23(k0, phi_deg):
    th0 = np.arctan2(-PH[k0, 1], -PH[k0, 0]); t = np.arccos(np.sqrt(6) / 4)     # ± 52.24°
    Va = np.array([np.cos(th0 + t), np.sin(th0 + t), 0, 0]); Vb = np.array([np.cos(th0 - t), np.sin(th0 - t), 0, 0])
    lam = 2 * np.cos(t) / 3; mu = np.sqrt(1 - lam * lam)
    Vs = [Va, Vb] + [np.r_[lam * PH[k0, :2], mu * np.cos(np.radians(phi_deg + 120 * j)), mu * np.sin(np.radians(phi_deg + 120 * j))] for j in range(3)]
    V = np.array(Vs); G = V @ V.T
    if np.abs(G - (1.25 * np.eye(5) - 0.25)).max() > 1e-9: raise SystemExit('not regular')
    return V
def caps_for(V, k0):
    # contact assigned to each set (W-vertices: the contact nearest; Π-vertices: k0) and the admissible cap radius
    out = []
    for k in range(5):
        if k < 2:
            c = int(np.argmax(PH[:, :2] @ V[k, :2]))
        else:
            c = k0
        D = max(np.degrees(np.arccos(np.clip(PH[c] @ (-V[j]), -1, 1))) for j in range(5) if j != k)
        out.append((c, 180 - EPS - D - 1e-6))
    return out
def depth_body(cells, V, caps):
    pn = make_pn(V); allp = np.vstack(cells); ix = np.repeat(np.arange(len(cells)), [len(c) for c in cells])
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)
    for k, (c, rho) in enumerate(caps):
        if rho > 0: sl[:, k] = np.maximum(sl[:, k], rho - np.degrees(np.arccos(np.clip(allp @ PH[c], -1, 1))))
    cs = np.full((len(cells), 5), np.inf); np.minimum.at(cs, ix, sl)          # per cell, per k: min slack
    return -(cs.max(1).min())                                                  # > 0: some cell misfits
# test bodies (exact witnessed directions)
X = np.load('Borsuk/agents/open3b/out/p3c.npy'); D = np.sqrt(c3b.dist2(X)); C15 = []
for i in range(len(X)):
    dirs = [X[i] - X[j] for j in range(len(X)) if abs(D[i, j] - 1) < 1e-9] + [X[i] / R]
    C15.append(np.array(dirs) / np.linalg.norm(dirs, axis=1, keepdims=True))
def star(k, na):
    p = P[k]; rng = np.random.default_rng(k); Q_, _ = np.linalg.qr(np.c_[p, rng.normal(size=(4, 3))]); E3 = Q_[:, 1:].T
    kk = np.arange(na) + 0.5; z = 1 - 2 * kk / na; th = np.pi * (1 + 5 ** 0.5) * kk; rr = np.sqrt(1 - z * z); S = np.c_[rr * np.cos(th), rr * np.sin(th), z]
    Y = -p / 2 + 0.5 * (S @ E3); cells = []
    capdirs = np.vstack([p / R, (p - Y) / np.linalg.norm(p - Y, axis=1, keepdims=True)]); cells.append(capdirs)
    for y in Y[: max(50, na // 4)]:
        a = y - p; b = 2 * y + p; a /= np.linalg.norm(a); b /= np.linalg.norm(b); tt = np.linspace(0, 1, 9)[:, None]; A = (1 - tt) * a + tt * b
        cells.append(A / np.linalg.norm(A, axis=1, keepdims=True))
    return cells
STARS = [star(k, NA) for k in range(3)]
grid = np.arange(0, 360, STEP)
for k0 in range(3):
    res = {'C15*': [], 'star1': [], 'star2': [], 'star3': []}
    for phi in grid:
        V = frame23(k0, phi); caps = caps_for(V, k0)
        res['C15*'].append(depth_body(C15, V, caps))
        for k in range(3): res[f'star{k+1}'].append(depth_body(STARS[k], V, caps))
    caps = caps_for(frame23(k0, 0.0), k0)
    print(f'free contact k0 = {k0 + 1}: caps (contact, radius) {[(c + 1, round(r_, 2)) for c, r_ in caps]}', flush=True)
    for nm, dv in res.items():
        dv = np.array(dv); print(f'   {nm:6s}: fitting φ fraction {np.mean(dv < 0):.3f}; best depth {dv.min():.3f}° at φ = {grid[np.argmin(dv)]:.1f}', flush=True)
