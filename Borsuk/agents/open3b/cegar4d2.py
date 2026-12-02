"""cegar4d.py - CEGAR certificate attempt for the FULL type-3 crux at r = 1/3 via Lemma FF (open3b, CERT.md).
Abstraction: X's far-pair endpoints live in the shell rho_T <= |x| <= R (central fans: same cell => angle <= 131.81 deg, so a pair with
|x - y| >= T needs both radii >= rho_T); boxes = cubed-hypersphere direction boxes (level m) x radial layers (L).  Exact box distance
bounds; possibly-far: max dist >= T; possibly-compatible: min dist <= 1 (lazy clauses); fan m blocked iff a chosen box pair may lie in
one closed cell and be far.  UNSAT => (floating-point pilot) no blocking configuration => by Lemma FF every compact admissible crux set
splits into 5 parts of diameter < T through one fan of the family.  Usage: cegar4d.py m L T NRAND ITERS SEED"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.linalg import expm
from pysat.solvers import Cadical153
m, L, T, NR, ITERS, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed); t0 = time.time(); R = c3b.R; P = c3b.P; Ph = P / R; tol = 1e-9
c32 = -2.0 / 3.0                                     # cos of the max angle (131.81 deg) inside one simplex cell
rhoT = (-(4 / 3) * R + np.sqrt((16 / 9) * R * R - 4 * (R * R - T * T))) / 2      # r^2 + R^2 + (4/3) r R = T^2
g = np.linspace(-1, 1, m + 1); dc = []; dr = []
for i in range(4):
    oth = [j for j in range(4) if j != i]
    for sg in (1.0, -1.0):
        A, B, Cc = np.meshgrid(np.arange(m), np.arange(m), np.arange(m), indexing='ij'); idx = np.c_[A.ravel(), B.ravel(), Cc.ravel()]
        lo = g[idx]; hi = g[idx + 1]
        ctr = np.zeros((len(idx), 4)); ctr[:, i] = sg; ctr[:, oth] = (lo + hi) / 2; ctr /= np.linalg.norm(ctr, axis=1, keepdims=True)
        r = np.zeros(len(idx))
        for cx in range(8):
            sel = np.array([(cx >> 0) & 1, (cx >> 1) & 1, (cx >> 2) & 1])
            cor = np.where(sel[None, :] == 1, hi, lo); U = np.zeros((len(idx), 4)); U[:, i] = sg; U[:, oth] = cor
            U /= np.linalg.norm(U, axis=1, keepdims=True); r = np.maximum(r, np.arccos(np.clip(np.sum(U * ctr, 1), -1, 1)))
        dc.append(ctr); dr.append(r)
dc = np.vstack(dc); dr = np.concatenate(dr)
edges = np.linspace(rhoT, R, L + 1)
cen = []; ra = []; r1 = []; r2 = []
for l in range(L):
    cen.append(dc); ra.append(dr); r1.append(np.full(len(dc), edges[l])); r2.append(np.full(len(dc), edges[l + 1]))
cen = np.vstack(cen); ra = np.concatenate(ra); r1 = np.concatenate(r1); r2 = np.concatenate(r2)
def mind2(cosg, a1, a2, b1, b2):
    """min over r in [a1,a2], r' in [b1,b2] of r^2 + r'^2 - 2 r r' cosg  (vectorised)"""
    best = np.full(np.broadcast(cosg, a1, b1).shape, np.inf)
    for rr in (a1, a2):
        rp = np.clip(rr * cosg, b1, b2); best = np.minimum(best, rr * rr + rp * rp - 2 * rr * rp * cosg)
    for rp in (b1, b2):
        rr = np.clip(rp * cosg, a1, a2); best = np.minimum(best, rr * rr + rp * rp - 2 * rr * rp * cosg)
    return best
def maxd2(cosg, a1, a2, b1, b2):
    out = np.full(np.broadcast(cosg, a1, b1).shape, -np.inf)
    for rr in (a1, a2):
        for rp in (b1, b2): out = np.maximum(out, rr * rr + rp * rp - 2 * rr * rp * cosg)
    return out
# domain: compatible with each contact
angc = np.arccos(np.clip(cen @ Ph.T, -1, 1))
keep = np.ones(len(cen), bool)
for k in range(3):
    lo = np.maximum(angc[:, k] - ra, 0); keep &= mind2(np.cos(lo), r1, r2, np.full(len(cen), R), np.full(len(cen), R)) <= 1 + tol
cen, ra, r1, r2 = cen[keep], ra[keep], r1[keep], r2[keep]
cen = np.vstack([Ph, cen]); ra = np.r_[np.zeros(3), ra]; r1 = np.r_[np.full(3, R), r1]; r2 = np.r_[np.full(3, R), r2]; N = len(cen)
rmax = ra.max()
print(f'boxes {N - 3} (m={m}, L={L}) r_max {np.degrees(rmax):.2f} deg, shell [{rhoT:.4f}, {R:.4f}], T={T}; {time.time()-t0:.1f}s', flush=True)
# candidate pairs: possibly far (max dist >= T) and possibly compatible (min dist <= 1).  Far needs angle >= gmin_far.
gfar = np.arccos(np.clip((2 * R * R - T * T) / (2 * R * R), -1, 1))       # angle needed at radius R
tree = cKDTree(cen); I, J = [], []
for s in range(0, N, 1000):
    lst = tree.query_ball_point(-cen[s:s + 1000], 2 * np.sin((np.pi - (gfar - 2 * rmax)) / 2))
    for a, Lst in enumerate(lst):
        b = s + a; Lb = np.array(Lst, dtype=np.int64); Lb = Lb[Lb > b]
        if len(Lb) == 0: continue
        ang = np.arccos(np.clip(cen[Lb] @ cen[b], -1, 1))
        hi = np.minimum(ang + ra[Lb] + ra[b], np.pi); lo = np.maximum(ang - ra[Lb] - ra[b], 0)
        ok = (maxd2(np.cos(hi), r1[b], r2[b], r1[Lb], r2[Lb]) >= T * T - tol) & (mind2(np.cos(lo), r1[b], r2[b], r1[Lb], r2[Lb]) <= 1 + tol)
        I.append(np.full(ok.sum(), b)); J.append(Lb[ok])
I = np.concatenate(I); J = np.concatenate(J)
print(f'candidate pairs {len(I)}; {time.time()-t0:.1f}s', flush=True)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
eps = 2 * np.sin(ra / 2)
def reach_of(D, idx=None):
    Cn = cen if idx is None else cen[idx]; e = eps if idx is None else eps[idx]
    S = Cn @ D.T; return (S - S.max(1, keepdims=True)) >= -2 * e[:, None] - tol
iu = np.triu_indices(4, 1)
def rot(p):
    A = np.zeros((4, 4)); A[iu] = p; return expm(A - A.T)
s_ = Cadical153(); nv = N
for b in range(3): s_.add_clause([b + 1])
s_.set_phases([-(b + 1) for b in range(3, N)])   # prefer sparse fake sets
def add_fan(D):
    global nv
    rch = reach_of(D); common = np.any(rch[I] & rch[J], 1); bi, bj = I[common], J[common]
    src = np.r_[bi, bj]; dst = np.r_[bj, bi]; o = np.argsort(src, kind='stable'); src, dst = src[o], dst[o]
    st = np.searchsorted(src, np.arange(N + 1)); clause = []
    for b in np.unique(src):
        Pp = dst[st[b]:st[b + 1]]; nv += 1; a = nv
        s_.add_clause([-a, int(b) + 1]); s_.add_clause([-a] + [int(p) + 1 for p in Pp]); clause.append(a)
    s_.add_clause(clause); return int(common.sum())
def box_badness(D, Sidx):
    rch = reach_of(D, Sidx); C = cen[Sidx]; ang = np.arccos(np.clip(C @ C.T, -1, 1))
    hi = np.minimum(ang + ra[Sidx][:, None] + ra[Sidx][None, :], np.pi)
    md = np.sqrt(np.maximum(maxd2(np.cos(hi), r1[Sidx][:, None], r2[Sidx][:, None], r1[Sidx][None, :], r2[Sidx][None, :]), 0))
    same = (rch.astype(np.int8) @ rch.T.astype(np.int8)) > 0; np.fill_diagonal(same, False)
    return float(np.max(np.where(same, md, 0)))
fams = []
while len(fams) < NR:
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); D = V5 @ Q.T
    if len(set(np.argmax(Ph @ D.T, 1).tolist())) == 3: fams.append(D)
npairs = [add_fan(D) for D in fams]
print(f'{len(fams)} random fans added (bad pairs per fan ~{int(np.mean(npairs))}); vars {nv}; {time.time()-t0:.1f}s', flush=True)
lazy = 0
for it in range(ITERS):
    while True:
        if not s_.solve():
            print(f'UNSAT: no blocking configuration (pilot, float) with {len(fams)} fans, m={m}, L={L}, T={T}; lazy {lazy}; {time.time()-t0:.1f}s', flush=True)
            np.save(f'Borsuk/agents/open3b/aws/cegar4dv2_fans_m{m}_L{L}_T{T}_s{seed}.npy', np.array(fams)); sys.exit(0)
        Sb = np.flatnonzero(np.array(s_.get_model()[:N]) > 0)
        C = cen[Sb]; ang = np.arccos(np.clip(C @ C.T, -1, 1)); lo = np.maximum(ang - ra[Sb][:, None] - ra[Sb][None, :], 0)
        md = mind2(np.cos(lo), r1[Sb][:, None], r2[Sb][:, None], r1[Sb][None, :], r2[Sb][None, :])
        bad = np.argwhere(np.triu(md > 1 + tol, 1))
        if len(bad) == 0: break
        for a, b in bad: s_.add_clause([-(int(Sb[a]) + 1), -(int(Sb[b]) + 1)])
        lazy += len(bad)
    best = (np.inf, None)
    for k in range(1500):
        A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); v = box_badness(V5 @ Q.T, Sb)
        if v < best[0]: best = (v, Q)
    Q0 = best[1]; val = best[0]; D = V5 @ Q0.T
    for sc in (0.1, 0.03):
        r = minimize(lambda p: box_badness(V5 @ (Q0 @ rot(p)).T, Sb), np.zeros(6), method='Nelder-Mead', options={'maxiter': 1500, 'initial_simplex': np.vstack([np.zeros(6), sc * np.eye(6)])})
        if r.fun < val: val = r.fun; Q0 = Q0 @ rot(r.x); D = V5 @ Q0.T
    print(f'iter {it}: fake set {len(Sb)} boxes; best escape fan box-badness {val:.4f} (need < {T}); fans {len(fams)}; lazy {lazy}; {time.time()-t0:.1f}s', flush=True)
    if val >= T:
        np.save(f'Borsuk/agents/open3b/aws/cegar4dv2_obst_m{m}_L{L}_s{seed}.npy', np.c_[cen[Sb], ra[Sb], r1[Sb], r2[Sb]])
        print('BOX-LEVEL OBSTRUCTION -> refine', flush=True); break
    fams.append(D); add_fan(D)
print('end', time.time() - t0)


