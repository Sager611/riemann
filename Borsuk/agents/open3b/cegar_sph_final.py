"""cegar_sph_final.py - FINAL CHECK for a fixed fan family (open3b): rebuild the spherical box abstraction, add all fan clauses, run the
lazy compatibility loop to UNSAT, and dump a DIMACS CNF (fan clauses + contact units + all lazy clauses) for an independent
kissat/drat-trim run, plus the family directions and the lazy pairs.  Usage: cegar_sph_final.py m T FAMILY.npy OUTPREFIX
ORIGINAL DOC: cegar_sph.py - PILOT CEGAR for a box-abstraction certificate of CF0 on SPHERICAL crux sets (open3b).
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
m, T = int(sys.argv[1]), float(sys.argv[2]); FAM = np.load(sys.argv[3]); OUT = sys.argv[4]; seed = 0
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
CLAUSES = []
def addc(cl):
    s_.add_clause(cl); CLAUSES.append(cl)
for b in range(3): addc([b + 1])
s_.set_phases([-(b + 1) for b in range(3, N)])
def add_fan(D):
    global nv
    rch = reach_of(D); common = np.any(rch[I] & rch[J], 1); bi, bj = I[common], J[common]
    src = np.r_[bi, bj]; dst = np.r_[bj, bi]; o = np.argsort(src, kind='stable'); src, dst = src[o], dst[o]
    st = np.searchsorted(src, np.arange(N + 1)); clause = []; nl = 0
    for b in np.unique(src):
        P = dst[st[b]:st[b + 1]]; nv += 1; a = nv
        addc([-a, int(b) + 1]); addc([-a] + [int(p) + 1 for p in P]); clause.append(a); nl += len(P)
    addc(clause); return int(common.sum())
def box_badness(D, Sidx):
    rch = reach_of(D, Sidx); C = cen[Sidx]; ang = np.arccos(np.clip(C @ C.T, -1, 1)) + rad[Sidx][:, None] + rad[Sidx][None, :]
    same = (rch.astype(np.int8) @ rch.T.astype(np.int8)) > 0; np.fill_diagonal(same, False)
    return float(np.max(np.where(same, ang, 0)))
for D in FAM: add_fan(D)
print(f'family {len(FAM)} fans; vars {nv}; clauses {len(CLAUSES)}; {time.time()-t0:.1f}s', flush=True)
lazy = []
while True:
    if not s_.solve():
        print(f'UNSAT with {len(FAM)} fans; lazy clauses {len(lazy)}; {time.time()-t0:.1f}s', flush=True); break
    Sb = np.flatnonzero(np.array(s_.get_model()[:N]) > 0)
    C = cen[Sb]; lo = np.arccos(np.clip(C @ C.T, -1, 1)) - rad[Sb][:, None] - rad[Sb][None, :]
    bad = np.argwhere(np.triu(lo > C120 + 1e-9, 1))
    if len(bad) == 0:
        print('SAT: fake blocking set of', len(Sb), 'boxes -> family insufficient at this resolution', flush=True); sys.exit(1)
    for a, b in bad:
        cl = [-(int(Sb[a]) + 1), -(int(Sb[b]) + 1)]; addc(cl); lazy.append((int(Sb[a]), int(Sb[b])))
np.save(OUT + '_lazy.npy', np.array(lazy, dtype=np.int32)); np.save(OUT + '_family.npy', FAM)
np.save(OUT + '_boxes.npy', np.c_[cen, rad])
with open(OUT + '.cnf', 'w') as fh:
    fh.write(f'p cnf {nv} {len(CLAUSES)}\n')
    for cl in CLAUSES: fh.write(' '.join(map(str, cl)) + ' 0\n')
print('wrote', OUT + '.cnf', len(CLAUSES), 'clauses', flush=True)

