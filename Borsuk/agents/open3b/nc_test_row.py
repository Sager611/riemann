"""nc_test_row.py - NC(β) for a GENERAL contact triangle (open3b N7, the row r < 1/3): the NC frame of the best-matching equilateral
triangle (W-rotation α fitted to the actual contact directions), contact caps around the ACTUAL contacts with radius
β_k = 180° − ε* − D_k − 0.01°, D_k = max angle from p̂_k to T_k (via cone projection), so O_k stays antipodal-free (Prop. NC's argument).
r = |p_k|² from the set's first three rows.  Usage: nc_test_row.py NS NB files...
ORIGINAL: nc_test.py - the contact-anchored normal cover NC(β) (normal4 Prop. NC = open3b symmetric frame α = 0, in NORMAL space) on finite
crux sets with PESSIMISTIC cells L_X(y) = {u ∈ S³ : y − u ∈ Ω_X} (normal4 xconf_lib.rows_minus).  (open3b, review 2013 START 1)
A cell fits colour k if all its sample points lie in O_k = N°_eps(T_k) ∪ cap°(p̂_k, 65.9°) (k <= 2) or N°_eps(T_k) (k = 3, 4),
eps = arccos sqrt(5/6) = 24.0948°, T_k = argmax <u, V_k(β)> (sym_fan.frame(0, β)).  O_k are open and antipodal-free (Prop. NC), so
any fitting colouring is proper on diametral pairs.  Reports, per set: active cells, and over the β grid the number of misfit cells;
the β with fewest misfits.  Sampling: NS rejection samples per cell inside cap(ŷ, 31°) + the LDP point (approximate containment).
Usage: nc_test.py NS NB files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b'); sys.path.insert(0, 'Borsuk/agents/open3b/nrm')
import numpy as np
from scipy.optimize import nnls
import xconf_lib as xl
from sym_fan import frame
NS, NB = int(sys.argv[1]), int(sys.argv[2])
EPS = np.arccos(np.sqrt(5 / 6))
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def make_pn(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; best = np.zeros(len(X)); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; P = lam @ Gs; Rr = X - P
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(P[ok], axis=1); done |= ok
        return best
    return pn
def ldp_pt(A, b):
    E = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=50 * E.shape[1]); rr = E @ lam - f
    u = -rr[:4] / rr[4]; return u / np.linalg.norm(u)
rng = np.random.default_rng(11)
def samples(X, i, A, b):
    c = X[i] / np.linalg.norm(X[i]); out = [ldp_pt(A, b)[None]]; tot = 0; tries = 0
    while tot < NS and tries < 30:
        U = rng.normal(size=(60 * NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, axis=1)]
        out.append(U); tot += len(U); tries += 1
    return np.vstack(out)[:NS + 1]
for f in sys.argv[3:]:
    X = np.load(f)[:, :4]; n = len(X); r = float(np.max(np.sum(X[:3] ** 2, 1))); PH = X[:3] / np.linalg.norm(X[:3], axis=1, keepdims=True)
    # best W-rotation α of the equilateral reference (contact k <-> V_k), then cap radii
    angs = np.degrees(np.arctan2(PH[:, 1], PH[:, 0]))
    fitb = (1e9, 0.0)
    for al in np.arange(-60, 60, 0.05):
        ideal = 90 + al + 120 * np.arange(3); dev = np.abs((angs - ideal + 180) % 360 - 180).max()
        if dev < fitb[0]: fitb = (dev, al)
    ALPHA = fitb[1]
    RM = [xl.rows_minus(X, X[i], r) for i in range(n)]
    act = [i for i in range(n) if xl.ldp(*RM[i]) <= 1 + 1e-9]
    S = {i: samples(X, i, *RM[i]) for i in act}
    allp = np.vstack([S[i] for i in act]); idx = np.concatenate([[i] * len(S[i]) for i in act])
    capang = np.degrees(np.arccos(np.clip(allp @ PH[:3].T, -1, 1)))            # (P, 3) angle to the contacts
    def cap_radii(be):
        pn0 = make_pn(frame(ALPHA, be)); out = []
        for k in range(3):
            q = -PH[k][None]; m = pn0(q, k)[0]
            D = np.degrees(np.arccos(-m)) if m > 0 else 90.0
            out.append(180.0 - np.degrees(EPS) - D - 0.01)
        return np.array(out)
    res = []; uniq = np.array(act); pos = {i: t for t, i in enumerate(uniq)}; ix = np.array([pos[i] for i in idx])
    for bb in range(NB):
        be = 2 * np.pi * bb / NB; pn = make_pn(frame(ALPHA, be)); CR = cap_radii(be)
        sl = np.stack([np.degrees(EPS) - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)   # slack in N(T_k)
        sl[:, :3] = np.maximum(sl[:, :3], CR[None] - capang)
        cs = np.full((len(uniq), 5), np.inf)
        np.minimum.at(cs, ix, sl)                                                    # per cell: min over samples
        best = cs.max(1); mis = int((best <= 0).sum())
        res.append((mis, float(best.min()), np.degrees(be)))
    nz = sum(1 for t in res if t[0] == 0); top = max(res, key=lambda t: t[1])
    print(f"{f.split('/')[-1]:28s} r {r:.4f} (contact deviation {fitb[0]:.2f}°, caps {np.round(cap_radii(0.0), 1).tolist()}) n {n} active {len(act)}: β with NO misfit {nz}/{NB}; best β = {top[2]:.1f}: min cell slack {top[1]:.2f}° "
          f"=> NC normal margin >= {2 * max(top[1], 0):.2f}° (sampled cells)", flush=True)
