"""export_tree: DR5TREE 2 file (LEAN_IFACE.md §3; per-corner number of pieces K) from a rebased (D'') tree pickle (agent dr5).  Generator: HiGHS proposes multipliers,
which are rounded to integers / 2^MS and re-verified exactly here (Fractions); ref_check.py re-verifies the file independently.
Usage: DR5_DNUM=813717991675 export_tree.py TREE.pkl AGG.npz SLICEIDX OUT.txt [MS]"""
import sys, pickle, time, math, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
from boxlib import PR, kk
d = pickle.load(open(sys.argv[1], 'rb')); T0, T1 = d['slice']; JS = int(sys.argv[3]); OUT = sys.argv[4]; MS = int(sys.argv[5]) if len(sys.argv) > 5 else 40
G = np.load(sys.argv[2]); QD = qbuild.build(str(T0) if T0 != 0 else '0', str(T1), G)
A_f = np.array(d['Q']['A'], float); b_f = np.array(d['Q']['b'], float)
assert np.array_equal(QD['A'], A_f) and np.array_equal(QD['b'], b_f), 'Q rows differ from qbuild'
assert [tuple(map(float, t)) for t in QD['bounds']] == [tuple(map(float, t)) for t in d['Q']['bounds']], 'bounds differ from qbuild'
NQ = len(A_f); assert NQ == 66
psd = [np.array(v, float) for v in d['Q']['psd']]
def I(x, e):
    v = Fr(x) * 2**e; assert v.denominator == 1, (x, e); return v.numerator
class LazyRows:
    """exact rows (Fractions) computed on demand: Q rows, then PSD rows (memory: only referenced rows are materialised)"""
    def __init__(s): s.c = {}
    def get(s, i):
        if i not in s.c:
            if i < NQ: s.c[i] = ([Fr(t) for t in A_f[i]], Fr(b_f[i]))
            else:
                vv = [Fr(t) for t in psd[i - NQ]]; row = [Fr(0)] * 11
                for k, (a, b) in enumerate(PR): row[k] = -vv[a] * vv[b]
                row[10] = -sum(vv) ** 2; s.c[i] = (row, -sum(vv[a] * vv[b] for a, b in PR))
        return s.c[i]
LR = LazyRows()
V_ = np.array(psd) if psd else np.zeros((0, 5)); ia_ = np.array([a for a, b in PR]); ib_ = np.array([b for a, b in PR])
Rp = np.zeros((len(V_), 11)); Rp[:, :10] = -V_[:, ia_] * V_[:, ib_]; Rp[:, 10] = -V_.sum(1) ** 2
ROWS_f = np.vstack([A_f, Rp]); RHS_f = np.r_[b_f, -(V_[:, ia_] * V_[:, ib_]).sum(1)]
NROW = len(ROWS_f)
B0 = [(Fr(lo), Fr(hi)) for lo, hi in d['Q']['bounds']]
YB = [(Fr(float(lo)), Fr(float(hi))) for lo, hi in zip(d['Q']['ylo'], d['Q']['yhi'])]
out = []; W = out.append
ACT = set()          # PSD rows used so far (warm start of the active set; generator only, the file lists global row indices)
def lp_active(cf, Rf, Hf, bf, nfix):
    """LP over the rows 0..nfix-1 (always) and an active subset of the PSD rows nfix..; rows violated by the optimum are added until
    none is.  Returns (status, x, duals as a dict global row -> value)."""
    npsd_ = len(Rf) - nfix - NX; act = sorted(i for i in ACT if i < npsd_)
    while True:
        idx = list(range(NQ)) + [NQ + i for i in act] + list(range(NQ + npsd_, len(Rf)))
        res = linprog(-cf, A_ub=Rf[idx], b_ub=Hf[idx], bounds=bf, method='highs')
        if res.status != 0: return res.status, None, None, idx
        x = res.x; viol = Rf[NQ:NQ + npsd_] @ x - Hf[NQ:NQ + npsd_]
        new = [i for i in np.argsort(-viol)[:50] if viol[i] > 1e-9 and i not in act]
        if not new:
            y = -res.ineqlin.marginals; du = {idx[k]: y[k] for k in range(len(idx)) if y[k] > 0}
            for g in du:
                if NQ <= g < NQ + npsd_: ACT.add(g - NQ)
            return 0, x, du, idx
        act = sorted(set(act) | set(int(i) for i in new))
def certify(c0, c, extra, box, phase1_ok=True):
    """returns (kind, [(row, u_int)], exact value) with u = u_int / 2^MS"""
    global NX
    NX = len(extra)
    def RH(i): return LR.get(i) if i < NROW else extra[i - NROW]
    Rf = np.vstack([ROWS_f] + [np.array([[float(t) for t in r]]) for r, h in extra]) if extra else ROWS_f
    Hf = np.r_[RHS_f, [float(h) for r, h in extra]] if extra else RHS_f
    bf = [(float(lo), float(hi)) for lo, hi in box]
    st, x, du, idx = lp_active(-np.array([float(t) for t in c]) * -1, Rf, Hf, bf, NQ)
    class _R: pass
    res = _R(); res.status = st; res.message = 'lp status %d' % st
    if st == 0:
        lst = []
        for i, yv in sorted(du.items()):
            u = int(round(float(yv) * 2**MS))
            if u > 0: lst.append((int(i), u))
        val = Fr(c0); e = list(c)
        for i, u in lst:
            uf = Fr(u, 2**MS); Ri, Hi = RH(i); val += uf * Hi
            for k in range(11):
                if Ri[k] != 0: e[k] -= uf * Ri[k]
        for k in range(11): lo, hi = box[k]; val += max(e[k] * lo, e[k] * hi)
        return 'U', lst, val
    assert res.status == 2 and phase1_ok, res.message
    Rf1 = np.c_[Rf, -np.ones(len(Rf))]
    res = linprog(np.r_[np.zeros(len(c)), 1.0], A_ub=Rf1, b_ub=Hf, bounds=bf + [(0, 1)], method='highs'); assert res.status == 0, res.message
    y = -res.ineqlin.marginals; lst = []
    for i in np.flatnonzero(y > 0):
        u = int(round(float(y[i]) * 2**MS))
        if u > 0: lst.append((int(i), u))
    val = Fr(0); e = [Fr(0)] * 11; et = Fr(-1)
    for i, u in lst:
        uf = Fr(u, 2**MS); Ri, Hi = RH(i); val += uf * Hi; et += uf
        for k in range(11):
            if Ri[k] != 0: e[k] -= uf * Ri[k]
    for k in range(11): lo, hi = box[k]; val += max(e[k] * lo, e[k] * hi)
    val += max(Fr(0), et)
    return 'Z', lst, val
def wcert(kind, lst): W('%s %d %s' % (kind, len(lst), ' '.join('%d %d' % t for t in lst)))
W('DR5TREE 2'); cell = d['info']['cell']; W('SLICE %d CELL %d' % (JS, cell))
W('T ' + ' '.join(str(int(d['Tint'][i][j])) for i in range(4) for j in range(4)))
W('YBOX ' + ' '.join('%d %d' % (I(lo, 30), I(hi, 30)) for lo, hi in YB))
W('NPSD %d' % len(psd))
for v in psd: W('P ' + ' '.join(str(I(float(t), 20)) for t in v))
W('MS %d' % MS); W('YCERT')
for k in range(11):
    c = [Fr(0)] * 11; c[k] = Fr(1); kind, lst, val = certify(0, c, (), B0, False); assert kind == 'U' and val <= YB[k][1], ('ybox hi', k, float(val - YB[k][1])); wcert('U', lst)
    c[k] = Fr(-1); kind, lst, val = certify(0, c, (), B0, False); assert kind == 'U' and val <= -YB[k][0], ('ybox lo', k); wcert('U', lst)
KSEQ = (1, 2, 3, 6, 12); KCOUNT = {}
def Emat(s):
    q = [1 - t for t in s]; Q = [[Fr(0)] * 5 for _ in range(5)]
    for k, (a, b) in enumerate(PR): Q[a][b] = Q[b][a] = q[k]
    return [[Q[0][j+1] if j == l else (Q[0][j+1] + Q[0][l+1] - Q[j+1][l+1]) / 2 for l in range(4)] for j in range(4)]
Ez = Emat([Fr(0)] * 10); EKb = [[[Emat([Fr(int(i == k)) for i in range(10)])[j][l] - Ez[j][l] for l in range(4)] for j in range(4)] for k in range(10)]
p = [cell] + [a for a in range(5) if a != cell]; sg = [kk(p[a], p[b]) for a, b in PR]
Ey = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(11)]
for kp in range(10):
    for j in range(4):
        for l in range(4): Ey[sg[kp]][j][l] += EKb[kp][j][l]
W0 = [Fr(float(t)) for t in d['W0']]; Wm = [[Fr(float(t)) for t in row] for row in d['Wm']]
c0v = [(W0[p[j+1]] - W0[p[0]]) / 2 for j in range(4)]; cyv = [[(Wm[p[j+1]][k] - Wm[p[0]][k]) / 2 for j in range(4)] for k in range(11)]
e0 = [Ez[j][j] for j in range(4)]; ey = [[Ey[k][j][j] for j in range(4)] for k in range(11)]
def qf(M, u, v): return sum(u[i] * M[i][j] * v[j] for i in range(4) for j in range(4) if M[i][j] != 0)
def G_aff(x, m):
    nu, th, t00 = m[:4], m[4:8], m[8]; Th = sum(th); Tp = Th + t00
    assert min(nu) >= 0 and min(th) >= 0 and t00 >= 0 and Tp > 0
    w = [x[j] + nu[j] - 2 * th[j] for j in range(4)]
    g0 = qf(Ez, w, w) / (4 * Tp) + sum(w[j] * e0[j] for j in range(4)) / 2 - sum(nu[j] * c0v[j] for j in range(4)) + Th + t00
    g = [qf(Ey[k], w, w) / (4 * Tp) + sum(w[j] * ey[k][j] for j in range(4)) / 2 - sum(nu[j] * cyv[k][j] for j in range(4)) for k in range(11)]
    return g0, g
Tm = [[Fr(int(d['Tint'][i][j]), 2**24) for j in range(4)] for i in range(4)]
def mv(M, v): return [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
def aff_range(c0, ck):
    return (c0 + sum(min(ck[k] * YB[k][0], ck[k] * YB[k][1]) for k in range(11)), c0 + sum(max(ck[k] * YB[k][0], ck[k] * YB[k][1]) for k in range(11)))
worst = [None]
def corner(xc, d0, z):
    mp, mm = z[:9], z[10:19]; assert z[9] == 0 and z[19] == 0
    W('M ' + ' '.join(str(I(t, 24)) for t in mp + mm))
    gp0, gp = G_aff(xc, mp); gm0, gm = G_aff([-t for t in xc], mm)
    n0 = qf(Ez, d0, d0); nk = [qf(Ey[k], d0, d0) for k in range(11)]
    dl = [xc[j] - d0[j] for j in range(4)]; dl0 = qf(Ez, d0, dl); dlk = [qf(Ey[k], d0, dl) for k in range(11)]
    nlo, nhi = aff_range(n0, nk); dlo, dhi = aff_range(dl0, dlk); dmax = max(abs(dlo), abs(dhi)); assert nlo > 0
    r0 = Fr(math.floor(math.sqrt(float(nlo)) * 2**20), 2**20); r1 = Fr(math.ceil(math.sqrt(float(nhi)) * 2**20), 2**20)
    while r0 * r0 > nlo: r0 -= Fr(1, 2**20)
    while r1 * r1 < nhi: r1 += Fr(1, 2**20)
    assert 0 < r0 <= r1
    for KK in KSEQ:                                  # adaptive number of pieces: the first K whose pieces all certify
        rs = [r0 + (r1 - r0) * i / KK for i in range(KK + 1)]; certs = []
        for i in range(KK):
            ra, rb = rs[i], rs[i + 1]; inr = 2 / (ra + rb); cc = dmax * max(abs(1 / ra - inr), abs(1 / rb - inr))
            l0 = ra + (n0 - ra * ra) / (ra + rb) + dl0 * inr - cc; lk = [nk[k] / (ra + rb) + dlk[k] * inr for k in range(11)]
            extra = [(nk, rb * rb - n0), ([-t for t in nk], n0 - ra * ra)]
            kind, lst, val = certify(gp0 + gm0 - l0, [gp[k] + gm[k] - lk[k] for k in range(11)], extra, YB)
            if val >= 0: certs = None; break
            certs.append((kind, lst, val))
        if certs is not None: break
    assert certs is not None, 'corner claim fails for every K'
    KCOUNT[KK] = KCOUNT.get(KK, 0) + 1
    W('R %d %d %d' % (I(r0, 20), I(r1, 20), KK))
    for kind, lst, val in certs:
        if kind == 'U' and (worst[0] is None or val > worst[0]): worst[0] = val
        wcert(kind, lst)
toks = d['out']; pos = 0; nleaf = [0]; t0 = time.time()
def tree(v0, h, ax):
    global pos
    t = toks[pos]; pos += 1
    if t[0] == 'L':
        W('L'); fr = [i for i in range(4) if i != ax]; d0 = mv(Tm, v0); zs = t[1]
        for c in range(8):
            u = v0[:]
            for q in range(3): u[fr[q]] += h if (c >> q) & 1 else -h
            corner(mv(Tm, u), d0, [Fr(float(v)) for v in zs[c]])
        nleaf[0] += 1
        if nleaf[0] % 100 == 0: print('  leaves', nleaf[0], 't %.0f' % (time.time() - t0), 'act', len(ACT), file=sys.stderr, flush=True)
        return
    assert t[0] == 'N'; W('N'); fr = [i for i in range(4) if i != ax]; h2 = h / 2
    for a in range(8):
        c = v0[:]
        for q in range(3): c[fr[q]] += h2 if (a >> q) & 1 else -h2
        tree(c, h2, ax)
facets = []
while pos < len(toks):
    t = toks[pos]; assert t[0] == 'FACET' and t[2] == -1; facets.append((t[1], pos)); pos += 1
    # skip this facet's subtree to find the next one
    def skip():
        global pos
        t = toks[pos]; pos += 1
        if t[0] == 'N':
            for _ in range(8): skip()
    skip()
assert sorted(a for a, _ in facets) == [0, 1, 2, 3]
for ax, start in sorted(facets):
    pos = start + 1; W('FACET %d' % ax); v0 = [Fr(0)] * 4; v0[ax] = Fr(-1); tree(v0, Fr(1), ax)
W('END')
open(OUT, 'w').write('\n'.join(out) + '\n')
print('EXPORT OK', OUT, 'leaves', nleaf[0], 'pieces per corner', dict(sorted(KCOUNT.items())), 'worst', float(worst[0]), 'MS', MS, 't', round(time.time() - t0, 1))
