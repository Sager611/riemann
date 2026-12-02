"""lazysat_sph.py - PILOT: box-abstraction certificate for CF0 on SPHERICAL crux sets (open3b).
Claim certified on UNSAT: every admissible X on the circumsphere (angular diameter <= 120 deg, containing the three contacts) has,
among the M central fans, one whose cells all have angular X-diameter < thT (T = 2R sin(thT/2)).
Abstraction (sound for UNSAT): cubed-hypersphere boxes b (centre c_b, angular radius r_b); X -> {b : X meets b}; pairs of chosen
boxes must have min-angle <= 120 (lazy clauses); fan m blocked iff some chosen pair (or contact-box pair) may lie in one cell at
angle >= thT.  Usage: lazysat_sph.py m T M SEED [MAXROUNDS]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.spatial import cKDTree
from pysat.solvers import Cadical153
m, T, M, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); MAXR = int(sys.argv[5]) if len(sys.argv) > 5 else 200
rng = np.random.default_rng(seed); t0 = time.time()
thT = 2 * np.arcsin(T / (2 * c3b.R)); C120 = np.radians(120.0)
Ph = c3b.P / c3b.R
# ---- boxes
g = np.linspace(-1, 1, m + 1); cen = []; rad = []
for i in range(4):
    oth = [j for j in range(4) if j != i]
    for sg in (1.0, -1.0):
        for a in range(m):
            for b in range(m):
                for c in range(m):
                    lo = np.array([g[a], g[b], g[c]]); hi = np.array([g[a + 1], g[b + 1], g[c + 1]])
                    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
                    U = np.zeros((8, 4)); U[:, i] = sg; U[:, oth] = corners; U /= np.linalg.norm(U, axis=1, keepdims=True)
                    ctr = np.zeros(4); ctr[i] = sg; ctr[oth] = (lo + hi) / 2; ctr /= np.linalg.norm(ctr)
                    cen.append(ctr); rad.append(np.max(np.arccos(np.clip(U @ ctr, -1, 1))))
cen = np.array(cen); rad = np.array(rad)
angc = np.arccos(np.clip(cen @ Ph.T, -1, 1))                      # (N, 3)
keep = np.all(angc - rad[:, None] <= C120 + 1e-12, 1)
cen, rad, angc = cen[keep], rad[keep], angc[keep]; N = len(cen); rmax = rad.max()
print(f'boxes {N} (m={m}), r_max {np.degrees(rmax):.2f} deg, thT {np.degrees(thT):.2f} deg, {time.time()-t0:.1f}s', flush=True)
# ---- candidate pairs: may be bad (max angle >= thT) and may be compatible (min angle <= 120)
tree = cKDTree(cen)
chord = lambda th: 2 * np.sin(th / 2)
I, J = [], []
for s in range(0, N, 2000):
    # partners with centre angle in [thT - 2 rmax, 120 + 2 rmax]: query near -c within 180 - (thT - 2rmax)
    lst = tree.query_ball_point(-cen[s:s + 2000], chord(np.pi - (thT - 2 * rmax)))
    for a, L in enumerate(lst):
        b = s + a; L = np.array(L, dtype=np.int64); L = L[L > b]
        if len(L) == 0: continue
        ang = np.arccos(np.clip(cen[L] @ cen[b], -1, 1))
        ok = (ang + rad[L] + rad[b] >= thT) & (ang - rad[L] - rad[b] <= C120)
        I.append(np.full(ok.sum(), b)); J.append(L[ok])
I = np.concatenate(I); J = np.concatenate(J)
print(f'candidate pairs {len(I)}, {time.time()-t0:.1f}s', flush=True)
# contact-box candidate bad pairs
cb_ok = (angc + rad[:, None] >= thT)                               # (N, 3): box may be >= thT from contact k
# ---- fans
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar():
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); return Q * np.sign(np.diag(Rr))
fans = []
while len(fans) < M:
    Q = haar(); D = V5 @ Q.T; cc = np.argmax(Ph @ D.T, 1)
    if len(set(cc.tolist())) == 3: fans.append(D)
eps = 2 * np.sin(rad / 2)
s_ = Cadical153(); nv = N           # z_b = b+1
def newvar():
    global nv
    nv += 1; return nv
nlit = 0
for D in fans:
    S = cen @ D.T                                                  # (N, 5)
    reach = (S - S.max(1, keepdims=True)) >= -2 * eps[:, None]     # (N, 5)
    common = np.any(reach[I] & reach[J], 1)
    bi, bj = I[common], J[common]
    # contact-box bad
    Sc = Ph @ D.T; ccell = np.argmax(Sc, 1)
    cbad = np.zeros(N, bool)
    for k in range(3): cbad |= cb_ok[:, k] & reach[:, ccell[k]]
    # encode: a_b -> z_b ; a_b -> OR partners
    order = np.argsort(np.r_[bi, bj], kind='stable'); src = np.r_[bi, bj][order]; dst = np.r_[bj, bi][order]
    starts = np.searchsorted(src, np.arange(N + 1))
    fan_clause = [int(b) + 1 for b in np.flatnonzero(cbad)]
    for b in np.unique(src):
        P = dst[starts[b]:starts[b + 1]]
        a = newvar(); s_.add_clause([-a, int(b) + 1]); s_.add_clause([-a] + [int(p) + 1 for p in P]); fan_clause.append(a); nlit += len(P) + 3
    s_.add_clause(fan_clause); nlit += len(fan_clause)
print(f'fans {M}: literals {nlit}, vars {nv}, {time.time()-t0:.1f}s', flush=True)
# ---- lazy incompatibility loop
added = 0
for rnd in range(MAXR):
    ok = s_.solve()
    if not ok:
        print(f'UNSAT after {rnd} rounds, {added} lazy clauses, {time.time()-t0:.1f}s  => CERTIFIED (pilot abstraction)', flush=True); break
    mdl = np.array(s_.get_model()[:N]) > 0; Sb = np.flatnonzero(mdl)
    # incompatible pairs among chosen boxes
    C = cen[Sb]; ang = np.arccos(np.clip(C @ C.T, -1, 1)); lo = ang - rad[Sb][:, None] - rad[Sb][None, :]
    bad = np.argwhere(np.triu(lo > C120, 1))
    if len(bad) == 0:
        print(f'round {rnd}: FAKE BLOCKING SET of {len(Sb)} boxes (pairwise compatible), {time.time()-t0:.1f}s', flush=True)
        np.save(f'Borsuk/agents/open3b/out/lazysph_fake_m{m}_s{seed}.npy', np.c_[cen[Sb], rad[Sb]]); break
    for a, b in bad: s_.add_clause([-(int(Sb[a]) + 1), -(int(Sb[b]) + 1)])
    added += len(bad)
    if rnd % 5 == 0: print(f'round {rnd}: chosen {len(Sb)}, added {len(bad)} (total {added}), {time.time()-t0:.1f}s', flush=True)

