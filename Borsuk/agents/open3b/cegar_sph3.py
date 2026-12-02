"""cegar_sph.py - PILOT CEGAR for a box-abstraction certificate of CF0 on SPHERICAL crux sets (open3b).
Adversary = SAT over cubed-hypersphere boxes (lazy pairwise-compatibility clauses) for a box set blocking every fan of the family;
defender = a central fan optimised to escape the found box set at box level.  UNSAT => CERTIFIED (floating-point pilot): every
spherical admissible X has a fan of the family with all cells of angular X-diameter < thT.
Usage: cegar_sph.py m T NRAND ITERS SEED"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.linalg import expm
from pysat.solvers import Cadical153
m, T, NR, ITERS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); t0 = time.time()
thT = 2 * np.arcsin(T / (2 * c3b.R)); C120 = np.radians(120.0); Ph = c3b.P / c3b.R
g = np.linspace(-1, 1, m + 1); cen = []; rad = []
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
        cen.append(ctr); rad.append(r)
cen = np.vstack(cen); rad = np.concatenate(rad)
angc = np.arccos(np.clip(cen @ Ph.T, -1, 1)); keep = np.all(angc - rad[:, None] <= C120 + 1e-9, 1)
cen, rad, angc = cen[keep], rad[keep], angc[keep]; N = len(cen); rmax = rad.max()
# add contacts as zero-radius boxes (always chosen)
cen = np.vstack([Ph, cen]); rad = np.r_[np.zeros(3), rad]; N += 3
tree = cKDTree(cen); I, J = [], []
for s in range(0, N, 2000):
    lst = tree.query_ball_point(-cen[s:s + 2000], 2 * np.sin((np.pi - (thT - 2 * rmax)) / 2))
    for a, L in enumerate(lst):
        b = s + a; L = np.array(L, dtype=np.int64); L = L[L > b]
        if len(L) == 0: continue
        ang = np.arccos(np.clip(cen[L] @ cen[b], -1, 1))
        ok = (ang + rad[L] + rad[b] >= thT - 1e-9) & (ang - rad[L] - rad[b] <= C120 + 1e-9)
        I.append(np.full(ok.sum(), b)); J.append(L[ok])
I = np.concatenate(I); J = np.concatenate(J); angIJ = np.arccos(np.clip(np.sum(cen[I] * cen[J], 1), -1, 1))
print(f'boxes {N - 3} (m={m}) r_max {np.degrees(rmax):.2f} thT {np.degrees(thT):.2f}; candidate pairs {len(I)}; {time.time()-t0:.1f}s', flush=True)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
eps = 2 * np.sin(rad / 2)
def reach_of(D, idx=None):
    Cn = cen if idx is None else cen[idx]; e = eps if idx is None else eps[idx]
    S = Cn @ D.T; return (S - S.max(1, keepdims=True)) >= -2 * e[:, None]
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
    st = np.searchsorted(src, np.arange(N + 1)); clause = []; nl = 0
    for b in np.unique(src):
        P = dst[st[b]:st[b + 1]]; nv += 1; a = nv
        s_.add_clause([-a, int(b) + 1]); s_.add_clause([-a] + [int(p) + 1 for p in P]); clause.append(a); nl += len(P)
    s_.add_clause(clause); return int(common.sum())
def box_badness(D, Sidx):
    rch = reach_of(D, Sidx); C = cen[Sidx]; ang = np.arccos(np.clip(C @ C.T, -1, 1)) + rad[Sidx][:, None] + rad[Sidx][None, :]
    same = (rch.astype(np.int8) @ rch.T.astype(np.int8)) > 0; np.fill_diagonal(same, False)
    return float(np.max(np.where(same, ang, 0)))
fams = []
while len(fams) < NR:
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); D = V5 @ Q.T
    if len(set(np.argmax(Ph @ D.T, 1).tolist())) == 3: fams.append(D)
for D in fams: add_fan(D)
print(f'{len(fams)} random fans added; vars {nv}; {time.time()-t0:.1f}s', flush=True)
lazy = 0
for it in range(ITERS):
    while True:
        if not s_.solve():
            print(f'UNSAT: CERTIFIED (pilot, float) with {len(fams)} fans at m={m}, T={T}; lazy clauses {lazy}; {time.time()-t0:.1f}s', flush=True)
            np.save(f'Borsuk/agents/open3b/aws/cegar_sphv3_fans_m{m}_T{T}_s{seed}.npy', np.array(fams)); sys.exit(0)
        Sb = np.flatnonzero(np.array(s_.get_model()[:N]) > 0)
        C = cen[Sb]; lo = np.arccos(np.clip(C @ C.T, -1, 1)) - rad[Sb][:, None] - rad[Sb][None, :]
        bad = np.argwhere(np.triu(lo > C120 + 1e-9, 1))
        if len(bad) == 0: break
        for a, b in bad: s_.add_clause([-(int(Sb[a]) + 1), -(int(Sb[b]) + 1)])
        lazy += len(bad)
    # fake blocking set Sb (pairwise compatible at box level). Defender: optimise a fan to escape it at box level.
    cands = []
    for k in range(1500):
        A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); cands.append((box_badness(V5 @ Q.T, Sb), Q))
    cands.sort(key=lambda t: t[0]); escapes = []
    for v0, Q0 in cands[:4]:
        val = v0
        for sc in (0.1, 0.03):
            r = minimize(lambda p: box_badness(V5 @ (Q0 @ rot(p)).T, Sb), np.zeros(6), method='Nelder-Mead', options={'maxiter': 1200, 'initial_simplex': np.vstack([np.zeros(6), sc * np.eye(6)])})
            if r.fun < val: val = r.fun; Q0 = Q0 @ rot(r.x)
        escapes.append((val, V5 @ Q0.T))
    escapes.sort(key=lambda t: t[0]); val, D = escapes[0]
    print(f'iter {it}: fake set {len(Sb)} boxes; best escape fan box-badness {np.degrees(val):.2f} deg (need < {np.degrees(thT):.2f}); fans {len(fams)}; lazy {lazy}; {time.time()-t0:.1f}s', flush=True)
    if val >= thT:
        np.save(f'Borsuk/agents/open3b/aws/cegar_sphv3_obst_m{m}_s{seed}.npy', np.c_[cen[Sb], rad[Sb]])
        print('BOX-LEVEL OBSTRUCTION (no fan escapes at this resolution) -> refine', flush=True); break
    for v, Dd in escapes[:3]:
        if v < thT: fams.append(Dd); add_fan(Dd)
print('end', time.time() - t0)






