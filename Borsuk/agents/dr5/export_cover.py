"""export_cover: DR5COVER file (LEAN_IFACE.md §4) for one slice (agent dr5).  Same mathematics as cover_check3.py (whose ExactRelax it
extends); HiGHS proposes multipliers, rounded to integers / 2^MS and verified exactly here; ref_check.py re-verifies the file.
Usage: DR5_DNUM=813717991675 export_cover.py T0 T1 AGG.npz SLICEIDX OUT.txt [MS] [I0 I1]"""
import sys, math, time, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/dr5')
import cover_check3 as cc
from cover_check3 import ExactRelax, MC, NV, PR, kk, zi
import qbuild, pickle
MS = int(sys.argv[6]) if len(sys.argv) > 6 else 40
def rint(x): return int(round(float(x) * 2**MS))
class Rec(ExactRelax):
    def __init__(s, lb, ub, out):
        super().__init__(lb, ub); s.out = out
    def add_cut(s, kind, data):
        super().add_cut(kind, data)
        if kind == 'psd': s.out.append('C P ' + ' '.join(str(int(Fr(t) * 2**20)) for t in data))
        else:
            m, mu = data; assert sum(mu) == 1 and min(mu) >= 0
            s.out.append('C H %d ' % m + ' '.join(str(int(t * 2**20)) for t in mu))
    def cert(s, c, res):
        """rounded multipliers; returns (exact value, text)"""
        y = -res.ineqlin.marginals; mu = -res.eqlin.marginals
        U = [(int(i), rint(y[i])) for i in np.flatnonzero(y > 0)]; U = [(i, u) for i, u in U if u > 0]
        E = [(int(i), rint(mu[i])) for i in range(len(mu))]; E = [(i, u) for i, u in E if u != 0]
        e = dict((k, Fr(v)) for k, v in enumerate(c) if v != 0); val = Fr(0)
        for i, u in U:
            uf = Fr(u, 2**MS); r, h = s.row_exact(i); val += uf * h
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - uf * v
        for i, u in E:
            uf = Fr(u, 2**MS); r, h = s.eq[i]; val += uf * h
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - uf * v
        box = s.box_exact()
        for k, v in e.items():
            if v != 0: lo, hi = box[k]; val += max(v * lo, v * hi)
        txt = 'U %d %s E %d %s' % (len(U), ' '.join('%d %d' % t for t in U), len(E), ' '.join('%d %d' % t for t in E))
        return val, ' '.join(txt.split())
    def empty_cert(s):
        A, b, Aeq, beq, bnds = s.floats()
        A1 = np.vstack([np.c_[A, -np.ones(len(A))], np.c_[Aeq, -np.ones(6)], np.c_[-Aeq, -np.ones(6)]]); b1 = np.r_[b, beq, -beq]
        from scipy.optimize import linprog
        res = linprog(np.r_[np.zeros(NV), 1.0], A_ub=A1, b_ub=b1, bounds=bnds + [(0, 10)], method='highs')
        if res.status != 0: return None
        y = -res.ineqlin.marginals; nA = len(A)
        U = [(int(i), rint(y[i])) for i in range(nA) if y[i] > 0]; U = [(i, u) for i, u in U if u > 0]
        Ep = [(i, rint(y[nA + i])) for i in range(6) if y[nA + i] > 0]; Ep = [(i, u) for i, u in Ep if u > 0]
        En = [(i, rint(y[nA + 6 + i])) for i in range(6) if y[nA + 6 + i] > 0]; En = [(i, u) for i, u in En if u > 0]
        e = {}; et = Fr(-1); val = Fr(0)
        for i, u in U:
            uf = Fr(u, 2**MS); r, h = s.row_exact(i); val += uf * h; et += uf
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - uf * v
        for lst, sg in ((Ep, 1), (En, -1)):
            for i, u in lst:
                uf = Fr(u, 2**MS); r, h = s.eq[i]; val += sg * uf * h; et += uf
                for k, v in r.items(): e[k] = e.get(k, Fr(0)) - sg * uf * v
        box = s.box_exact()
        for k, v in e.items():
            if v != 0: lo, hi = box[k]; val += max(v * lo, v * hi)
        val += max(Fr(0), 10 * et)
        if val >= 0: return None
        txt = 'Z U %d %s E %d %s N %d %s' % (len(U), ' '.join('%d %d' % t for t in U), len(Ep), ' '.join('%d %d' % t for t in Ep), len(En), ' '.join('%d %d' % t for t in En))
        return ' '.join(txt.split())
    def solve2(s, c, maxit=25):
        """('val', value, cert) | ('empty', None, cert1) | ('fail', None, None)"""
        for it in range(maxit):
            res = s.lp(c)
            if res.status == 2:
                z = s.empty_cert(); return ('empty', None, z) if z else ('fail', None, None)
            if res.status != 0: return 'fail', None, None
            if s.gen_cuts(res.x) == 0 or it == maxit - 1:
                v, t = s.cert(c, res); return 'val', v, t
        return 'fail', None, None
def block(blo, bhi, depth, T0, T1, BETA, RHO, C_int):
    """returns (status, lines)"""
    lb = [Fr(0)] * 10 + [cc.R0] + list(blo); ub = [cc.SMAX] * 10 + [cc.R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
    for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - cc.H2 / min(ub[11 + a], ub[11 + b]) ** 2))
    if any(lb[k] > ub[k] for k in range(16)): return 'empty', ['T']
    out = []; X = Rec(lb, ub, out)
    for k in range(16):
        for sgn in (1, -1):
            c = [0] * NV; c[k] = sgn; st, val, t = X.solve2(c)
            if st == 'empty': out.append(t); return 'empty', out
            if st == 'fail': continue
            if sgn == 1:
                nb = Fr(math.ceil(val * 2**30), 2**30)
                if nb < X.ub[k]: X.ub[k] = nb; out.append('V %d 1 %d %s' % (k, int(nb * 2**30), t))
            else:
                nb = Fr(math.floor(-val * 2**30), 2**30)
                if nb > X.lb[k]: X.lb[k] = nb; out.append('V %d -1 %d %s' % (k, int(nb * 2**30), t))
            if X.lb[k] > X.ub[k]: return 'empty', out
    ok = True
    for ci, cvec in enumerate(C_int):
        c = [0] * NV
        for k in range(10): c[k] = int(cvec[k])
        st, val, t = X.solve2(c)
        if st == 'empty': out.append(t); return 'empty', out
        if st == 'fail' or val > BETA[ci]: ok = False; break
        out.append('F ' + t)
    if ok:
        c = [0] * NV; c[10] = 1; st, val, t = X.solve2(c)
        if st == 'empty': out.append(t); return 'empty', out
        if st == 'val' and val <= RHO: out.append('Q ' + t); return 'ok', out
        ok = False
    if depth >= 2: return 'FAIL', out
    sub = ['S']
    for mask in range(16):
        lo = list(blo); hi = list(bhi)
        for a in range(4):
            mid = (blo[a] + bhi[a]) / 2
            if mask >> a & 1: lo[a] = mid
            else: hi[a] = mid
        if any(lo[a] > hi[a + 1] for a in range(3)): sub.append('X'); continue
        lo4 = max(1 - sum(hi[:4]), lo[3], cc.LMIN, blo[4]); hi4 = min(1 - sum(lo[:4]), cc.LMAX, bhi[4])
        if lo4 > hi4: sub.append('X'); continue
        lo[4], hi[4] = lo4, hi4
        st, lines = block(lo, hi, depth + 1, T0, T1, BETA, RHO, C_int)
        if st == 'FAIL': return 'FAIL', lines
        sub += lines
    return 'ok-split', sub
if __name__ == '__main__':
    T0s, T1s = sys.argv[1], sys.argv[2]; T0, T1 = Fr(T0s), Fr(T1s); G = np.load(sys.argv[3]); JS = int(sys.argv[4]); OUT = sys.argv[5]
    QD = qbuild.build(T0s, T1s, G); C_int, _ = qbuild.int_dirs()
    BETA = [Fr(float(v)) for v in QD['b'][:len(C_int)]]; RHO = Fr(QD['bounds'][10][1])
    import os
    PK = os.environ.get('DR5_BOXPKL', 'Borsuk/agents/dr5/out/boxes_exact_128.pkl'); boxes = pickle.load(open(PK, 'rb'))
    if cc.BAND != 'A': assert 'std' in PK, 'bands below 3/8: use the standard enumeration up to LMAX = 1 - 2 r_lo (mk_boxes_std.py)'
    I0, I1 = (int(sys.argv[7]), int(sys.argv[8])) if len(sys.argv) > 8 else (0, len(boxes))
    t0 = time.time(); n = {'ok': 0, 'empty': 0, 'ok-split': 0}
    with open(OUT, 'w') as f:
        if I0 == 0:
            def q(x): x = Fr(x); return '%d %d' % (x.numerator, x.denominator)
            f.write('DR5COVER 1\nSLICE %d\nLMIN %s LMAX %s RLO %s RHI %s H2 %s SMAX 23 25 GRID 128 MS %d\n' % (JS, q(cc.LMIN), q(cc.LMAX), q(cc.R0), q(cc.R1), q(cc.H2), MS))
        for bi in range(I0, min(I1, len(boxes))):
            blo, bhi = boxes[bi]; ks = [math.floor(blo[a] * 128) for a in range(4)]
            st, lines = block(blo, bhi, 0, T0, T1, BETA, RHO, C_int)
            assert st != 'FAIL', ('box fails', bi)
            n[st] += 1; f.write('B %d %d %d %d\n' % tuple(ks) + '\n'.join(lines) + '\n')
        if I1 >= len(boxes): f.write('END\n')
    print('EXPORT COVER OK', OUT, 'boxes', I1 - I0, n, 'MS', MS, 't', round(time.time() - t0, 1))
