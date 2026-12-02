"""ref_check: reference verifier for the dr5 certificate files (LEAN_IFACE.md v2 §3-§5): DR5Q + DR5TREE (+ DR5COVER).  Reads only the
text files; exact rationals (Fractions); no LP solver; independent of the generators.  This is the specification of lean7's checker.
Usage: ref_check.py DR5Q.txt FILE...      prints one OK line per file or raises."""
import sys, time, math
from fractions import Fraction as Fr
PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
def kk(a, b): return PR.index((min(a, b), max(a, b)))
class Toks:
    """streaming whitespace tokenizer (constant memory)"""
    def __init__(s, path):
        def gen():
            with open(path) as f:
                for line in f:
                    for t in line.split(): yield t
        s.g = gen(); s.i = 0
    def w(s, expect=None):
        v = next(s.g); s.i += 1
        if expect is not None: assert v == expect, (expect, v, s.i)
        return v
    def n(s): return int(s.w())
    def at_end(s):
        for _ in s.g: return False
        return True
def read_q(path):
    T = Toks(path); T.w('DR5Q'); T.w('1'); T.w('DNUM'); D = Fr(T.n(), 2 ** T.n()); T.w('NDIR'); nd = T.n(); DIR = []
    for _ in range(nd): T.w('DIR'); DIR.append([T.n() for _ in range(10)])
    T.w('NSLICE'); ns = T.n(); SL = []
    for j in range(ns):
        T.w('SLICE'); assert T.n() == j; t0 = Fr(T.n(), T.n()); t1 = Fr(T.n(), T.n())
        T.w('BETA'); beta = [Fr(T.n(), 2**24) for _ in range(nd)]
        T.w('BOUNDS'); bnd = [(Fr(T.n(), 2**30), Fr(T.n(), 2**30)) for _ in range(11)]
        T.w('RULE'); rule = [Fr(T.n(), 4096) for _ in range(5)]
        SL.append({'T0': t0, 'T1': t1, 'beta': beta, 'bounds': bnd, 'rule': rule})
    T.w('END')
    return {'D': D, 'DIR': DIR, 'SL': SL}
def q_rows(Q, j):
    """rows R y <= H over y = (s_0..s_9, r): 65 facets, then -sum s <= -D"""
    R = [[Fr(c) for c in d] + [Fr(0)] for d in Q['DIR']]; H = list(Q['SL'][j]['beta'])
    R.append([Fr(-1)] * 10 + [Fr(0)]); H.append(-Q['D'])
    return R, H
def psd_row(v):
    row = [Fr(0)] * 11
    for k, (a, b) in enumerate(PR): row[k] = -v[a] * v[b]
    row[10] = -sum(v) ** 2
    return row, -sum(v[a] * v[b] for a, b in PR)
def cert_value(c0, c, R, H, lst, box, phase1):
    """bound certificate (phase1 False) or phase-1 certificate (t in [0, 1])"""
    val = Fr(0) if phase1 else Fr(c0); e = [Fr(0)] * len(box) if phase1 else list(c); et = Fr(-1)
    for i, u in lst:
        assert u > 0; val += u * H[i]; et += u
        for k, rk in enumerate(R[i]):
            if rk: e[k] -= u * rk
    for k, (lo, hi) in enumerate(box): val += max(e[k] * lo, e[k] * hi)
    if phase1: val += max(Fr(0), et)
    return val
def read_cert(T, MS):
    kind = T.w(); assert kind in ('U', 'Z'); n = T.n(); lst = [(T.n(), Fr(T.n(), 2**MS)) for _ in range(n)]
    return kind, lst
def rule_W(rule):
    """W_a(y) = W0[a] + sum_k Wm[a][k] y_k"""
    BH, BL, GL, KAP, K0 = rule; Dm = [[Fr(0)] * 11 for _ in range(5)]
    for k, (a, b) in enumerate(PR): Dm[a][k] += 1; Dm[b][k] += 1
    W0 = [Fr(0)] * 5; Wm = [[Fr(0)] * 11 for _ in range(5)]
    for a in (2, 3, 4): Wm[a] = [BH * t for t in Dm[a]]
    for a in (0, 1):
        Wm[a] = [BL * (Dm[0][k] + Dm[1][k]) / 2 + GL * Dm[a][k] for k in range(11)]; Wm[a][0] += KAP; W0[a] = K0
    return W0, Wm
def check_tree(path, Q):
    t_start = time.time(); T = Toks(path); T.w('DR5TREE'); ver = T.n(); assert ver in (1, 2); T.w('SLICE'); j = T.n(); T.w('CELL'); cell = T.n()
    T.w('T'); Tm = [[Fr(T.n(), 2**24) for _ in range(4)] for _ in range(4)]
    T.w('YBOX'); YB = [(Fr(T.n(), 2**30), Fr(T.n(), 2**30)) for _ in range(11)]
    T.w('NPSD'); npsd = T.n(); R, H = q_rows(Q, j)
    for _ in range(npsd):
        T.w('P'); r_, h_ = psd_row([Fr(T.n(), 2**20) for _ in range(5)]); R.append(r_); H.append(h_)
    T.w('MS'); MS = T.n(); T.w('YCERT'); B0 = Q['SL'][j]['bounds']
    for k in range(11):
        for sgn in (1, -1):
            kind, lst = read_cert(T, MS); assert kind == 'U'
            c = [Fr(0)] * 11; c[k] = Fr(sgn); v = cert_value(0, c, R, H, lst, B0, False)
            assert v <= (YB[k][1] if sgn == 1 else -YB[k][0]), ('YCERT', k, sgn)
    # T invertible (exact elimination)
    M = [r[:] for r in Tm]; det = Fr(1)
    for c in range(4):
        pv = next((i for i in range(c, 4) if M[i][c] != 0), None); assert pv is not None, 'T singular'
        if pv != c: M[c], M[pv] = M[pv], M[c]; det = -det
        det *= M[c][c]
        for i in range(c + 1, 4):
            f = M[i][c] / M[c][c]; M[i] = [M[i][l] - f * M[c][l] for l in range(4)]
    assert det != 0
    NP0 = None
    if ver == 1: T.w('NPIECE'); NP0 = T.n()
    # cell frame: E(y) = Ez + sum_k y_k Ey[k], relabelled so that the cell's contact is first
    p = [cell] + [a for a in range(5) if a != cell]
    def Emat(sv):
        q = [1 - t for t in sv]; QQ = [[Fr(0)] * 5 for _ in range(5)]
        for k, (a, b) in enumerate(PR): QQ[a][b] = QQ[b][a] = q[k]
        return [[QQ[0][jj + 1] if jj == l else (QQ[0][jj + 1] + QQ[0][l + 1] - QQ[jj + 1][l + 1]) / 2 for l in range(4)] for jj in range(4)]
    Ez = Emat([Fr(0)] * 10); Ey = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(11)]
    for kp, (a, b) in enumerate(PR):
        Ek = Emat([Fr(int(i == kp)) for i in range(10)]); ko = kk(p[a], p[b])
        for jj in range(4):
            for l in range(4): Ey[ko][jj][l] += Ek[jj][l] - Ez[jj][l]
    W0, Wm = rule_W(Q['SL'][j]['rule'])
    c0v = [(W0[p[jj + 1]] - W0[p[0]]) / 2 for jj in range(4)]; cyv = [[(Wm[p[jj + 1]][k] - Wm[p[0]][k]) / 2 for jj in range(4)] for k in range(11)]
    def qf(Mx, u, v): return sum(u[a] * Mx[a][b] * v[b] for a in range(4) for b in range(4) if Mx[a][b])
    def G(x, m):
        nu, th, t00 = m[:4], m[4:8], m[8]; Tp = sum(th) + t00
        assert min(nu) >= 0 and min(th) >= 0 and t00 >= 0 and Tp > 0, 'invalid multipliers'
        w = [x[a] + nu[a] - 2 * th[a] for a in range(4)]
        g0 = qf(Ez, w, w) / (4 * Tp) + sum(w[a] * Ez[a][a] for a in range(4)) / 2 - sum(nu[a] * c0v[a] for a in range(4)) + Tp
        g = [qf(Ey[k], w, w) / (4 * Tp) + sum(w[a] * Ey[k][a][a] for a in range(4)) / 2 - sum(nu[a] * cyv[k][a] for a in range(4)) for k in range(11)]
        return g0, g
    def rng(c0, ck): return (c0 + sum(min(ck[k] * YB[k][0], ck[k] * YB[k][1]) for k in range(11)), c0 + sum(max(ck[k] * YB[k][0], ck[k] * YB[k][1]) for k in range(11)))
    def mv(v): return [sum(Tm[a][b] * v[b] for b in range(4)) for a in range(4)]
    stats = {'leaves': 0, 'U': 0, 'Z': 0, 'worst': None}
    def corner(x, d0):
        T.w('M'); z = [Fr(T.n(), 2**24) for _ in range(18)]; T.w('R'); r0 = Fr(T.n(), 2**20); r1 = Fr(T.n(), 2**20)
        NP = NP0 if ver == 1 else T.n(); assert NP >= 1; stats['K%d' % NP] = stats.get('K%d' % NP, 0) + 1
        gp0, gp = G(x, z[:9]); gm0, gm = G([-t for t in x], z[9:])
        n0 = qf(Ez, d0, d0); nk = [qf(Ey[k], d0, d0) for k in range(11)]
        dl = [x[a] - d0[a] for a in range(4)]; dl0 = qf(Ez, d0, dl); dlk = [qf(Ey[k], d0, dl) for k in range(11)]
        nlo, nhi = rng(n0, nk); dlo, dhi = rng(dl0, dlk); dmax = max(abs(dlo), abs(dhi))
        assert nlo > 0 and 0 < r0 <= r1 and r0 * r0 <= nlo and r1 * r1 >= nhi, 'pieces do not cover the n-range'
        rs = [r0 + (r1 - r0) * i / NP for i in range(NP + 1)]
        nr = len(R)
        for i in range(NP):
            ra, rb = rs[i], rs[i + 1]; io = 2 / (ra + rb); cc = dmax * max(abs(1 / ra - io), abs(1 / rb - io))
            l0 = ra + (n0 - ra * ra) / (ra + rb) + dl0 * io - cc; lk = [nk[k] / (ra + rb) + dlk[k] * io for k in range(11)]
            R2 = R + [nk, [-t for t in nk]]; H2 = H + [rb * rb - n0, n0 - ra * ra]
            kind, lst = read_cert(T, MS); assert all(0 <= ii < nr + 2 for ii, _ in lst)
            v = cert_value(gp0 + gm0 - l0, [gp[k] + gm[k] - lk[k] for k in range(11)], R2, H2, lst, YB, kind == 'Z')
            assert v < 0, ('corner claim fails', kind, float(v)); stats[kind] += 1
            if kind == 'U' and (stats['worst'] is None or v > stats['worst']): stats['worst'] = v
    def tree(v0, h, ax):
        tok = T.w(); fr = [a for a in range(4) if a != ax]
        if tok == 'L':
            d0 = mv(v0)
            for c in range(8):
                u = v0[:]
                for q in range(3): u[fr[q]] += h if (c >> q) & 1 else -h
                corner(mv(u), d0)
            stats['leaves'] += 1; return
        assert tok == 'N', tok
        for a in range(8):
            c = v0[:]
            for q in range(3): c[fr[q]] += h / 2 if (a >> q) & 1 else -h / 2
            tree(c, h / 2, ax)
    for ax in range(4):
        T.w('FACET'); assert T.n() == ax; v0 = [Fr(0)] * 4; v0[ax] = Fr(-1); tree(v0, Fr(1), ax)
    T.w('END'); assert T.at_end()
    ks = ' '.join('%s:%d' % (k, v) for k, v in sorted(stats.items()) if k.startswith('K'))
    print('DR5TREE OK', path, 'slice', j, 'cell', cell, 'leaves', stats['leaves'], 'U', stats['U'], 'Z', stats['Z'], 'pieces', ks, 'worst %.3g' % float(stats['worst']), 't %.0f' % (time.time() - t_start))
def check_cover(path, Q):
    """DR5COVER: every sorted lambda-box of the slice is empty or maps (s, r) into Q_j (facets, r <= rho)."""
    t_start = time.time(); T = Toks(path); T.w('DR5COVER'); T.w('1'); T.w('SLICE'); j = T.n()
    def rat(): return Fr(T.n(), T.n())
    T.w('LMIN'); LMIN = rat(); T.w('LMAX'); LMAX = rat(); T.w('RLO'); RLO = rat(); T.w('RHI'); RHI = rat(); T.w('H2'); H2 = rat()
    T.w('SMAX'); SMAX = rat(); T.w('GRID'); GR = T.n(); T.w('MS'); MS = T.n()
    S = Q['SL'][j]; T0, T1 = S['T0'], S['T1']; BETA = S['beta']; RHO = S['bounds'][10][1]; DIR = Q['DIR']; D = Q['D']
    NV = 36
    def zi(a, b): return 16 + 4 * a + (b - (b > a))
    MCL = [(a, b, t) for a in range(5) for b in range(5) if b != a for t in range(4)]
    EQ = []
    for a in range(5):
        row = {zi(a, b): Fr(1) for b in range(5) if b != a}; row[10] = Fr(2); row[11 + a] = Fr(1); EQ.append((row, Fr(1)))
    EQ.append(({11 + a: Fr(1) for a in range(5)}, Fr(1)))
    FIXED = [({k: Fr(-1) for k in range(10)}, -D)] + [({11 + a: Fr(1), 12 + a: Fr(-1)}, Fr(0)) for a in range(4)]
    stats = {'boxes': 0, 'inside': 0, 'empty': 0, 'split': 0}
    def lam_box(ks):
        lo = [max(Fr(k, GR), LMIN) for k in ks]; hi = [min(Fr(k + 1, GR), LMAX) for k in ks]
        if any(lo[a] > hi[a] for a in range(4)): return None
        lo4 = max(1 - sum(hi), lo[3], LMIN); hi4 = min(1 - sum(lo), LMAX)
        if lo4 > hi4: return None
        return lo + [lo4], hi + [hi4]
    def verify_block(blo, bhi):
        lb = [Fr(0)] * 10 + [RLO] + list(blo); ub = [SMAX] * 10 + [RHI] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
        for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
        if any(lb[k] > ub[k] for k in range(16)): T.w('T'); stats['empty'] += 1; return
        tok = T.w()
        if tok == 'S':
            stats['split'] += 1
            for mask in range(16):
                lo = list(blo); hi = list(bhi)
                for a in range(4):
                    mid = (blo[a] + bhi[a]) / 2
                    if mask >> a & 1: lo[a] = mid
                    else: hi[a] = mid
                skip = any(lo[a] > hi[a + 1] for a in range(3))
                if not skip:
                    lo4 = max(1 - sum(hi[:4]), lo[3], LMIN, blo[4]); hi4 = min(1 - sum(lo[:4]), LMAX, bhi[4]); skip = lo4 > hi4
                if skip: T.w('X'); continue
                lo[4], hi[4] = lo4, hi4; verify_block(lo, hi)
            return
        cuts = []; nf = 0
        def rows():
            R = []
            for (a, b, t) in MCL:
                k = kk(a, b); Z = zi(a, b); L = 11 + b; sl, sh, ll, lh = lb[k], ub[k], lb[L], ub[L]
                if t == 0: R.append(({k: ll, L: sl, Z: Fr(-1)}, ll * sl))
                elif t == 1: R.append(({k: lh, L: sh, Z: Fr(-1)}, lh * sh))
                elif t == 2: R.append(({k: -lh, L: -sl, Z: Fr(1)}, -lh * sl))
                else: R.append(({k: -ll, L: -sh, Z: Fr(1)}, -ll * sh))
            return R + FIXED + cuts
        def box():
            bx = [(lb[k], ub[k]) for k in range(16)] + [None] * 20
            for a in range(5):
                for b in range(5):
                    if b != a:
                        k = kk(a, b); L = 11 + b; pr = [lb[k] * lb[L], lb[k] * ub[L], ub[k] * lb[L], ub[k] * ub[L]]; bx[zi(a, b)] = (min(pr), max(pr))
            return bx
        def read_list(tag):
            T.w(tag); n = T.n(); return [(T.n(), Fr(T.n(), 2**MS)) for _ in range(n)]
        def cert_val(c):
            U = read_list('U'); E = read_list('E'); R = rows(); e = dict(c); val = Fr(0)
            for i, u in U:
                assert u > 0; r, h = R[i]; val += u * h
                for k, v in r.items(): e[k] = e.get(k, Fr(0)) - u * v
            for i, u in E:
                r, h = EQ[i]; val += u * h
                for k, v in r.items(): e[k] = e.get(k, Fr(0)) - u * v
            bx = box()
            for k, v in e.items():
                if v != 0: lo, hi = bx[k]; val += max(v * lo, v * hi)
            return val
        first = tok
        while True:
            tok = first if first is not None else T.w(); first = None
            if tok == 'C':
                kind = T.w()
                if kind == 'P':
                    v = [Fr(T.n(), 2**20) for _ in range(5)]; row = {k: -v[a] * v[b] for k, (a, b) in enumerate(PR)}; row[10] = -sum(v) ** 2
                    cuts.append((row, -sum(v[a] * v[b] for a, b in PR)))
                else:
                    assert kind == 'H'; m = T.n(); mu = [Fr(T.n(), 2**20) for _ in range(4)]; assert min(mu) >= 0 and sum(mu) == 1
                    Tt = [b for b in range(5) if b != m]; row = {}; const = Fr(0)
                    for i, kq in enumerate(Tt): row[kk(m, kq)] = row.get(kk(m, kq), Fr(0)) + mu[i]; const += mu[i]
                    for i in range(4):
                        for l in range(i + 1, 4): k2 = kk(Tt[i], Tt[l]); row[k2] = row.get(k2, Fr(0)) - mu[i] * mu[l]; const -= mu[i] * mu[l]
                    cuts.append((row, const - H2 / ub[11 + m] ** 2))
            elif tok == 'V':
                k = T.n(); g = T.n(); val = Fr(T.n(), 2**30); assert g in (1, -1) and 0 <= k < 16
                v = cert_val({k: Fr(g)})
                if g == 1: assert v <= val, ('V', k, g); ub[k] = min(ub[k], val)
                else: assert v <= -val, ('V', k, g); lb[k] = max(lb[k], val)
                if lb[k] > ub[k]: stats['empty'] += 1; return
            elif tok == 'F':
                assert nf < len(DIR); v = cert_val({k: Fr(DIR[nf][k]) for k in range(10) if DIR[nf][k]}); assert v <= BETA[nf], ('facet', nf, float(v - BETA[nf])); nf += 1
            elif tok == 'Q':
                assert nf == len(DIR); v = cert_val({10: Fr(1)}); assert v <= RHO, 'rho'; stats['inside'] += 1; return
            elif tok == 'Z':
                U = read_list('U'); Ep = read_list('E'); En = read_list('N'); R = rows(); e = {}; et = Fr(-1); val = Fr(0)
                for i, u in U:
                    assert u > 0; r, h = R[i]; val += u * h; et += u
                    for k, vv in r.items(): e[k] = e.get(k, Fr(0)) - u * vv
                for lst, sg in ((Ep, 1), (En, -1)):
                    for i, u in lst:
                        assert u > 0; r, h = EQ[i]; val += sg * u * h; et += u
                        for k, vv in r.items(): e[k] = e.get(k, Fr(0)) - sg * u * vv
                bx = box()
                for k, vv in e.items():
                    if vv != 0: lo, hi = bx[k]; val += max(vv * lo, vv * hi)
                val += max(Fr(0), 10 * et); assert val < 0, 'phase 1'; stats['empty'] += 1; return
            else: raise AssertionError(('bad token', tok, T.i))
    g0 = math.floor(LMIN * GR); g1 = math.ceil(LMAX * GR)
    for k0 in range(g0, g1 + 1):
        for k1 in range(k0, g1 + 1):
            for k2 in range(k1, g1 + 1):
                for k3 in range(k2, g1 + 1):
                    bx = lam_box((k0, k1, k2, k3))
                    if bx is None: continue
                    T.w('B'); assert [T.n() for _ in range(4)] == [k0, k1, k2, k3]
                    stats['boxes'] += 1; verify_block(*bx)
    T.w('END'); assert T.at_end()
    print('DR5COVER OK', path, 'slice', j, stats, 't %.0f' % (time.time() - t_start))
if __name__ == '__main__':
    Q = read_q(sys.argv[1])
    for f in sys.argv[2:]:
        head = open(f).read(8)
        if head.startswith('DR5TREE'): check_tree(f, Q)
        elif head.startswith('DR5COVER'): check_cover(f, Q)
        else: raise ValueError('unknown file ' + f)
