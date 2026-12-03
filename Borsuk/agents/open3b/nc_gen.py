"""nc_gen.py - can ANY regular-simplex normal cover fit the witnessed cells of C15*-bodies? (open3b, after N9)
Cover O_k = N°_eps*(T_k(Q)) (k = 1..5), T_k(Q) = Voronoi cells of the rotated regular simplex Q·V0, no contact caps (caps need Prop. NC's
anchoring, which N9 kills).  Witnessed cells (in N(y) for every crux body containing X): hull of ŷ (if |y| = R) and the unit-partner
directions y − x.  Score(Q) = min over cells of max_k min over hull samples of slack_k = eps* − d(u, T_k(Q)); Score > 0 means every
witnessed cell fits (necessary for bodies, sampled).  Maximised by random restarts + local search on SO(4).  Usage: nc_gen.py FILE NREST NSTEP NH"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
F, NREST, NSTEP, NH = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(13)
R = 1 / np.sqrt(3); EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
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
X = np.load(F)[:, :4]; D = np.sqrt(c3b.dist2(X)); n = len(X)
cells = []
for i in range(n):
    dirs = [X[i] - X[j] for j in range(n) if abs(D[i, j] - 1) < 1e-9]
    if abs(np.linalg.norm(X[i]) - R) < 1e-9: dirs.append(X[i] / R)
    if len(dirs) < 2: continue
    Wv = np.array(dirs); Wv /= np.linalg.norm(Wv, axis=1, keepdims=True)
    lam = rng.dirichlet(np.ones(len(Wv)) * 0.4, size=NH); H = lam @ Wv; H /= np.linalg.norm(H, axis=1, keepdims=True)
    cells.append(np.vstack([Wv, H]))
print(f'{F.split("/")[-1]}: {n} points, {len(cells)} witnessed cells with >= 2 directions; max cell size (deg from centroid):',
      round(max(np.degrees(np.arccos(np.clip((C @ (C.mean(0) / np.linalg.norm(C.mean(0)))).min(), -1, 1))) for C in cells), 2), flush=True)
V0 = frame(0.0, 0.0); allp = np.vstack(cells); ix = np.repeat(np.arange(len(cells)), [len(C) for C in cells])
def score(Q):
    V = V0 @ Q.T; pn = make_pn(V)
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)
    cs = np.full((len(cells), 5), np.inf); np.minimum.at(cs, ix, sl); return cs.max(1).min()
def haar():
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
def small_rot(s):
    A = rng.normal(size=(4, 4)) * s; A = A - A.T; w, U = np.linalg.eigh(A @ A.T)
    from scipy.linalg import expm
    return expm(A)
best = (-1e9, None)
for r in range(NREST):
    Q = haar(); sc = score(Q); step = 0.2
    for t in range(NSTEP):
        Q2 = small_rot(step) @ Q; s2 = score(Q2)
        if s2 > sc: Q, sc = Q2, s2
        elif t % 40 == 39: step *= 0.7
    if sc > best[0]: best = (sc, Q)
    print(f'  restart {r}: score {sc:.3f}°  (best {best[0]:.3f}°)', flush=True)
print(f'BEST score over {NREST} restarts: {best[0]:.3f}° ({"some simplex cover fits every witnessed cell (sampled)" if best[0] > 0 else "no simplex cover found"})', flush=True)
np.save(f'Borsuk/agents/open3b/out/nc_gen_best_{F.split("/")[-1]}', best[1])
