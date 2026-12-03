"""ub_adapt.py - CONTACT-ADAPTED central fans (open3b): P(no closed cell holds a pair >= T) under Haar frames vs Haar conditioned on
'adapted' (the three contact directions lie in three distinct closed cells, and each contact's cell stays < 120° − M from it, i.e.
d(−p̂_k, T) >= 60° + M, so no 120°-partner of a contact can share its cell).  Decision: does adaptation raise the room of the union
bound UB(1) at r = 1/3 (Haar E_1 ≈ 0.40 on the contact star)?  Usage: ub_adapt.py NQ M T files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NQ, MARG, T = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); rng = np.random.default_rng(23)
R = 1 / np.sqrt(3)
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
def load(f):
    if f.endswith('.txt'): return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts(X):
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < 1e-6)
    for a, b, c in itertools.combinations(S[:400], 3):
        if all(abs(np.linalg.norm(X[i] - X[j]) - 1) < 1e-6 for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < 1e-6:
            return [a, b, c]
    return None
V0 = frame(0.0, 0.0)
def haar():
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
Qs = [haar() for _ in range(NQ)]
for f in sys.argv[4:]:
    X = load(f); n = len(X); ci = contacts(X)
    if ci is None: print(f'{f}: contacts not found'); continue
    U = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-300); ph = U[ci]
    I, J = [], []
    for s in range(0, n, 1500):
        d2 = ((X[s:s + 1500, None] - X[None]) ** 2).sum(-1); a, b = np.nonzero(d2 >= T * T - 1e-12); m = a + s < b; I.append(a[m] + s); J.append(b[m])
    I = np.concatenate(I); J = np.concatenate(J)
    ga = ad = gad = 0; EH = 0.0; EA = 0.0; EAnc = 0.0
    isc = np.isin(I, ci) | np.isin(J, ci); nrmX = np.linalg.norm(X, axis=1); sph = (nrmX[I] >= R - 2e-3) & (nrmX[J] >= R - 2e-3); EAs = 0.0; EAi = 0.0
    for Q in Qs:
        V = V0 @ Q.T; G = U @ V.T; M = G.max(1, keepdims=True); inc = G >= M - 1e-9
        both = inc[I] & inc[J]; badcells = both.any(0); good = not badcells.any(); ga += good; EH += badcells.sum()
        badnc = both[~isc].any(0).sum()
        cell = np.argmax(ph @ V.T, 1)
        if len(set(cell.tolist())) == 3:
            pn = make_pn(V); ok = True
            for k in range(3):
                d = np.degrees(np.arccos(np.clip(pn(-ph[k:k + 1], cell[k])[0], 0, 1)))
                if d < 60 + MARG: ok = False; break
            if ok: ad += 1; gad += good; EA += badcells.sum(); EAnc += badnc; EAs += both[~isc & sph].any(0).sum(); EAi += both[~isc & ~sph].any(0).sum()
    print(f'{f.split("/")[-1]:34s} n {n:5d}, pairs >= {T}: {len(I):6d}; Haar: P_good {ga / NQ:.3f}, E {EH / NQ:.3f} | adapted ({ad / NQ:.3f} of frames): '
          f'P_good {gad / max(ad, 1):.3f}, E {EA / max(ad, 1):.3f} (non-contact {EAnc / max(ad, 1):.3f}: sphere-sphere {EAs / max(ad, 1):.3f}, with an interior point {EAi / max(ad, 1):.3f})', flush=True)
