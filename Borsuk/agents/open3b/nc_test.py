"""nc_test.py - the contact-anchored normal cover NC(β) (normal4 Prop. NC = open3b symmetric frame α = 0, in NORMAL space) on finite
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
NS, NB = int(sys.argv[1]), int(sys.argv[2]); r = 1 / 3
EPS = np.arccos(np.sqrt(5 / 6)); CB = np.cos(np.radians(65.9))
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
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
    X = np.load(f)[:, :4]; n = len(X)
    RM = [xl.rows_minus(X, X[i], r) for i in range(n)]
    act = [i for i in range(n) if xl.ldp(*RM[i]) <= 1 + 1e-9]
    S = {i: samples(X, i, *RM[i]) for i in act}
    allp = np.vstack([S[i] for i in act]); idx = np.concatenate([[i] * len(S[i]) for i in act])
    capin = np.stack([allp @ PH[k] > CB for k in range(3)], 1)
    capang = np.degrees(np.arccos(np.clip(allp @ PH[:3].T, -1, 1)))            # (P, 3) angle to the contacts
    res = []; uniq = np.array(act); pos = {i: t for t, i in enumerate(uniq)}; ix = np.array([pos[i] for i in idx])
    for bb in range(NB):
        be = 2 * np.pi * bb / NB; pn = make_pn(frame(0.0, be))
        sl = np.stack([np.degrees(EPS) - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)   # slack in N(T_k)
        sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
        cs = np.full((len(uniq), 5), np.inf)
        np.minimum.at(cs, ix, sl)                                                    # per cell: min over samples
        best = cs.max(1); mis = int((best <= 0).sum())
        res.append((mis, float(best.min()), np.degrees(be)))
    nz = sum(1 for t in res if t[0] == 0); top = max(res, key=lambda t: t[1])
    print(f"{f.split('/')[-1]:28s} n {n} active {len(act)}: β with NO misfit {nz}/{NB}; best β = {top[2]:.1f}: min cell slack {top[1]:.2f}° "
          f"=> NC normal margin >= {2 * max(top[1], 0):.2f}° (sampled cells)", flush=True)
