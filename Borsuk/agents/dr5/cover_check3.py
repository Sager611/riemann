"""cover_check2: fast exact verification of the slice cover (agent dr5).  Same mathematics as cover_check.py; float matrices are built
incrementally, exact rows only for rows with nonzero dual (sparse), z variables bounded by exact products.  Trusted part: Fraction
arithmetic in ExactRelax.row_exact / safe_bound.  Usage: cover_check2.py T0 T1 AGG.npz I0 I1 OUT.jsonl"""
import sys, json, time, math, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
from slicelib import PR, kk, NV, zi, Gmat
from covlib import face_qp_exact as face_qp
import os
BAND = os.environ.get('DR5_BAND', 'A')
H2 = Fr(1, 256)
if BAND == 'A': LMIN = Fr(183, 2000); R0 = Fr(3, 8); R1 = Fr(759, 2000)
elif BAND == 'B': LMIN = Fr(2, 27); R0 = Fr(50351, 135868) + Fr(1, 256); R1 = Fr(3, 8)
elif BAND == 'C': LMIN = Fr(2, 27); R0 = Fr(3727, 10000); R1 = Fr(50351, 135868) + Fr(1, 256); H2 = Fr(9, 4096)    # band C, eta > 3/64
elif BAND == 'D1': LMIN = Fr(55, 1000); R0 = Fr(3715, 10000); R1 = Fr(3727, 10000); H2 = Fr(37, 1000) ** 2
else: raise ValueError(BAND)
LMAX = Fr(1, 4) if BAND == 'A' else 1 - 2 * R0    # (V2) lam_a <= 1 - 2r: < 1/4 only for r > 3/8
D = Fr(qbuild.D_NUM, 2 ** qbuild.D_EXP); SMAX = Fr(92, 100)
MC = []   # McCormick descriptors (a, b, type) in row order
for a in range(5):
    for b in range(5):
        if b != a:
            for t in range(4): MC.append((a, b, t))
class ExactRelax:
    def __init__(s, lb, ub):
        s.lb = list(lb); s.ub = list(ub); s.cuts = []; s.cut_rows_f = []; s.cut_rhs_f = []; s.cut_exact = []
        # fixed rows: Aeq (6), Sum s >= D, sorted (4)
        s.eq = []
        for a in range(5):
            row = {zi(a, b): Fr(1) for b in range(5) if b != a}; row[10] = Fr(2); row[11 + a] = Fr(1); s.eq.append((row, Fr(1)))
        s.eq.append(({11 + a: Fr(1) for a in range(5)}, Fr(1)))
        s.fixed = [({k: Fr(-1) for k in range(10)}, -D)] + [({11 + a: Fr(1), 12 + a: Fr(-1)}, Fr(0)) for a in range(4)]
    def zb(s, a, b):
        k = kk(a, b); L = 11 + b; p = [s.lb[k] * s.lb[L], s.lb[k] * s.ub[L], s.ub[k] * s.lb[L], s.ub[k] * s.ub[L]]; return min(p), max(p)
    def mc_exact(s, a, b, t):
        k = kk(a, b); Z = zi(a, b); L = 11 + b; sl, sh = s.lb[k], s.ub[k]; ll, lh = s.lb[L], s.ub[L]
        if t == 0: return {k: ll, L: sl, Z: Fr(-1)}, ll * sl
        if t == 1: return {k: lh, L: sh, Z: Fr(-1)}, lh * sh
        if t == 2: return {k: -lh, L: -sl, Z: Fr(1)}, -lh * sl
        return {k: -ll, L: -sh, Z: Fr(1)}, -ll * sh
    def add_cut(s, kind, data):
        if kind == 'psd':
            v = [Fr(t) for t in data]; row = {k: -v[a] * v[b] for k, (a, b) in enumerate(PR)}; row[10] = -sum(v) ** 2
            rhs = -sum(v[a] * v[b] for a, b in PR)
        else:
            m, mu = data; T = [b for b in range(5) if b != m]; row = {}; const = Fr(0)
            for i, kq in enumerate(T): row[kk(m, kq)] = row.get(kk(m, kq), Fr(0)) + mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4):
                    k2 = kk(T[i], T[j]); row[k2] = row.get(k2, Fr(0)) - mu[i] * mu[j]; const -= mu[i] * mu[j]
            rhs = const - H2 / s.ub[11 + m] ** 2    # valid with the CURRENT ub (only tightens later: rows stay valid)
        s.cut_exact.append((row, rhs)); rf = np.zeros(NV)
        for k, v in row.items(): rf[k] = float(v)
        s.cut_rows_f.append(rf); s.cut_rhs_f.append(float(rhs))
    def floats(s):
        key = tuple(s.lb) + tuple(s.ub)
        if getattr(s, '_fkey', None) == key and getattr(s, '_fncut', -1) == len(s.cut_rows_f): return s._fcache
        if getattr(s, '_fkey', None) == key and getattr(s, '_fbase', None) is not None:
            A0, b0, Aeq, beq, bnds, n0 = s._fbase
            A = np.vstack([A0] + [np.array(s.cut_rows_f)]) if s.cut_rows_f else A0; bv = np.r_[b0, s.cut_rhs_f]
            s._fcache = (A, bv, Aeq, beq, bnds); s._fncut = len(s.cut_rows_f); return s._fcache
        rows = []; rhs = []
        for (a, b, t) in MC:
            r, h = s.mc_exact(a, b, t); rf = np.zeros(NV)
            for k, v in r.items(): rf[k] = float(v)
            rows.append(rf); rhs.append(float(h))
        for r, h in s.fixed:
            rf = np.zeros(NV)
            for k, v in r.items(): rf[k] = float(v)
            rows.append(rf); rhs.append(float(h))
        A = np.vstack([np.array(rows)] + ([np.array(s.cut_rows_f)] if s.cut_rows_f else [])); bv = np.r_[rhs, s.cut_rhs_f]
        Aeq = np.zeros((6, NV)); beq = np.zeros(6)
        for i, (r, h) in enumerate(s.eq):
            for k, v in r.items(): Aeq[i, k] = float(v)
            beq[i] = float(h)
        bnds = [(float(s.lb[k]), float(s.ub[k])) for k in range(16)] + [None] * 20
        for a_ in range(5):
            for b_ in range(5):
                if b_ != a_: lo, hi = s.zb(a_, b_); bnds[zi(a_, b_)] = (float(lo), float(hi))
        s._fbase = (np.array(rows), np.array(rhs), Aeq, beq, bnds, len(rows)); s._fkey = key; s._fncut = len(s.cut_rows_f); s._fcache = (A, bv, Aeq, beq, bnds)
        return A, bv, Aeq, beq, bnds
    def row_exact(s, i):
        n = len(MC)
        if i < n: return s.mc_exact(*MC[i])
        if i < n + len(s.fixed): return s.fixed[i - n]
        return s.cut_exact[i - n - len(s.fixed)]
    def box_exact(s):
        box = [(s.lb[k], s.ub[k]) for k in range(16)] + [None] * 20
        for a in range(5):
            for b in range(5):
                if b != a: box[zi(a, b)] = s.zb(a, b)
        return box
    def safe_bound(s, c, res):
        """exact: c.v <= sum y_i h_i + sum mu_i h_eq_i + sum_k max(e_k lo_k, e_k hi_k), e = c - sum y_i row_i - sum mu_i eqrow_i."""
        y = -res.ineqlin.marginals; mu = -res.eqlin.marginals; e = dict((k, Fr(v)) for k, v in enumerate(c) if v != 0); bnd = Fr(0)
        for i in np.flatnonzero(y > 1e-15):
            yi = Fr(float(y[i])); r, h = s.row_exact(int(i)); bnd += yi * h
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - yi * v
        for i in np.flatnonzero(np.abs(mu) > 1e-15):
            mi = Fr(float(mu[i])); r, h = s.eq[int(i)]; bnd += mi * h
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - mi * v
        box = s.box_exact()
        for k, v in e.items():
            if v != 0: lo, hi = box[k]; bnd += max(v * lo, v * hi)
        return bnd
    def lp(s, c, eps=1e-9):
        """float LP on a slightly enlarged set (rhs + eps, bounds widened by eps): only proposes multipliers; the bound is verified
        exactly on the true rows/box (any multipliers u >= 0 are valid), so degenerate slivers do not break the check."""
        A, b, Aeq, beq, bnds = s.floats()
        bw = [(lo - eps, hi + eps) for lo, hi in bnds]
        A2 = np.vstack([A, Aeq, -Aeq]); b2 = np.r_[b + eps, beq + eps, -beq + eps]
        res = linprog(-np.array([float(t) for t in c]), A_ub=A2, b_ub=b2, bounds=bw, method='highs')
        if res.status == 0:
            y = -res.ineqlin.marginals; nA = len(A)
            class R_: pass
            out = R_(); out.status = 0; out.x = res.x; out.fun = res.fun
            out.ineqlin = R_(); out.ineqlin.marginals = -y[:nA]
            out.eqlin = R_(); out.eqlin.marginals = -(y[nA:nA + 6] - y[nA + 6:nA + 12])
            return out
        return res
    def empty_proof(s):
        """phase 1: max -t over {A v - t <= b, Aeq v - t <= beq, -Aeq v - t <= -beq, box, 0 <= t <= 10}; exact bound < 0 => empty."""
        A, b, Aeq, beq, bnds = s.floats()
        A1 = np.vstack([np.c_[A, -np.ones(len(A))], np.c_[Aeq, -np.ones(6)], np.c_[-Aeq, -np.ones(6)]]); b1 = np.r_[b, beq, -beq]
        res = linprog(np.r_[np.zeros(NV), 1.0], A_ub=A1, b_ub=b1, bounds=bnds + [(0, 10)], method='highs')
        if res.status != 0: return False
        y = -res.ineqlin.marginals; e = {NV: Fr(-1)}; bnd = Fr(0); nA = len(A)
        for i in np.flatnonzero(y > 1e-15):
            yi = Fr(float(y[i])); i = int(i)
            if i < nA: r, h = s.row_exact(i); r = dict(r)
            elif i < nA + 6: r, h = s.eq[i - nA]; r = dict(r)
            else: r0, h0 = s.eq[i - nA - 6]; r = {k: -v for k, v in r0.items()}; h = -h0
            r[NV] = Fr(-1); bnd += yi * h
            for k, v in r.items(): e[k] = e.get(k, Fr(0)) - yi * v
        box = s.box_exact() + [(Fr(0), Fr(10))]
        for k, v in e.items():
            if v != 0: lo, hi = box[k]; bnd += max(v * lo, v * hi)
        return bnd < 0
    def gen_cuts(s, v):
        added = 0; w, V = np.linalg.eigh(Gmat(v))
        if w[0] < -1e-10: s.add_cut('psd', [Fr(float(t)) for t in np.round(V[:, 0] * 2**20) / 2**20]); added += 1
        q = 1 - v[:10]; Q = np.zeros((5, 5))
        for k_, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k_]
        for m in range(5):
            T = [b for b in range(5) if b != m]; d2, mu = face_qp(Q[m, T], Q[np.ix_(T, T)])
            if mu is None or float(s.ub[11 + m]) ** 2 * d2 >= float(H2) - 1e-12: continue
            mq = [Fr(int(round(t * 2**20)), 2**20) for t in mu]; i = int(np.argmax(mu)); mq[i] += 1 - sum(mq)
            if min(mq) < 0: continue
            s.add_cut('eta', (m, mq)); added += 1
        return added
    def solve(s, c, maxit=25):
        """('val', exact upper bound of c.v) or ('empty', None) (exact phase-1 proof) or ('fail', None)."""
        for it in range(maxit):
            res = s.lp(c)
            if res.status == 2: return ('empty', None) if s.empty_proof() else ('fail', None)
            if res.status != 0: return 'fail', None
            if s.gen_cuts(res.x) == 0 or it == maxit - 1: return 'val', s.safe_bound(c, res)
        return 'fail', None
if __name__ == '__main__':
    T0s, T1s = sys.argv[1], sys.argv[2]; T0, T1 = Fr(T0s), Fr(T1s); G = np.load(sys.argv[3]); I0, I1 = int(sys.argv[4]), int(sys.argv[5]); OUT = sys.argv[6]
    QD = qbuild.build(T0s, T1s, G); C_int, _ = qbuild.int_dirs()
    BETA = [Fr(float(v)) for v in QD['b'][:len(C_int)]]; RHO = Fr(QD['bounds'][10][1])
    import os, pickle
    PK = 'Borsuk/agents/dr5/out/boxes_exact_128%s.pkl' % ('' if BAND == 'A' else '_' + BAND)
    if os.path.exists(PK): boxes = pickle.load(open(PK, 'rb'))
    else:
        assert BAND == 'A', 'bands B/C: box list = boxes_exact (LMAX 1/4) + mk_extra_boxes.py; build it first'
        from cover_check import boxes_exact
        boxes = boxes_exact(Fr(1, 128)); pickle.dump(boxes, open(PK, 'wb'))
    ONLY = None
    if len(sys.argv) > 7: ONLY = set(int(v) for v in sys.argv[7].split(','))
    def check_box(blo, bhi, depth):
        """returns (status, worst, ncuts); on failure splits lam_0..lam_3 (16 sub-boxes, lam_4 re-derived) up to depth 2."""
        lb = [Fr(0)] * 10 + [R0] + list(blo); ub = [SMAX] * 10 + [R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
        for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
        if any(lb[k] > ub[k] for k in range(16)): return 'empty-trivial', -1.0, 0
        X = ExactRelax(lb, ub); status = 'ok'; worst = -1.0
        for k in range(16):
            for sgn in (1, -1):
                c = [0] * NV; c[k] = sgn; st, val = X.solve(c)
                if st == 'empty': return 'empty', -1.0, len(X.cut_exact)
                if st == 'fail': continue          # OBBT is optional: keep the current bound
                if sgn == 1: X.ub[k] = min(X.ub[k], Fr(math.ceil(val * 2**30), 2**30))
                else: X.lb[k] = max(X.lb[k], Fr(math.floor(-val * 2**30), 2**30))
                if X.lb[k] > X.ub[k]: return 'empty', -1.0, len(X.cut_exact)
            if status != 'ok': break
        if status == 'ok':
            for ci, cvec in enumerate(C_int):
                c = [0] * NV
                for k in range(10): c[k] = int(cvec[k])
                st, val = X.solve(c)
                if st == 'empty': return 'empty', -1.0, len(X.cut_exact)
                if st == 'fail': status = 'FAIL lp'; break
                worst = max(worst, float(val - BETA[ci]))
                if val > BETA[ci]: status = 'FAIL facet %d (%.3g)' % (ci, float(val - BETA[ci])); break
        if status == 'ok':
            c = [0] * NV; c[10] = 1; st, val = X.solve(c)
            if st == 'val' and val > RHO: status = 'FAIL rho'
            if st == 'fail': status = 'FAIL lp'
        if status == 'ok' or depth >= 2: return status, worst, len(X.cut_exact)
        # split
        sub_w = max(worst, -1.0); n = 0
        for mask in range(16):
            lo = list(blo); hi = list(bhi)
            for a in range(4):
                mid = (blo[a] + bhi[a]) / 2
                if mask >> a & 1: lo[a] = mid
                else: hi[a] = mid
            if any(lo[a] > hi[a + 1] for a in range(3)): continue        # no sorted lambda in this sub-box
            lo4 = max(1 - sum(hi[:4]), lo[3], LMIN, blo[4]); hi4 = min(1 - sum(lo[:4]), LMAX, bhi[4])
            if lo4 > hi4: continue
            lo[4], hi[4] = lo4, hi4
            st, w_, nc = check_box(lo, hi, depth + 1); n += 1
            if st.startswith('FAIL'): return st + ' (sub %d)' % mask, w_, nc
            sub_w = max(sub_w, w_)
        return 'ok-split%d' % n, sub_w, 0
    with open(OUT, 'a') as f:
        for bi in range(I0, min(I1, len(boxes))):
            if ONLY is not None and bi not in ONLY: continue
            t0 = time.time(); blo, bhi = boxes[bi]
            st, w_, nc = check_box(blo, bhi, 0)
            f.write(json.dumps({'i': bi, 'status': st, 'worst_slack': w_, 'ncuts': nc, 't': round(time.time() - t0, 2)}) + '\n'); f.flush()
            continue
            t0 = time.time(); blo, bhi = boxes[bi]
            lb = [Fr(0)] * 10 + [R0] + list(blo); ub = [SMAX] * 10 + [R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
            for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
            if any(lb[k] > ub[k] for k in range(16)):
                f.write(json.dumps({'i': bi, 'status': 'empty-trivial', 't': 0}) + '\n'); f.flush(); continue
            X = ExactRelax(lb, ub); status = 'ok'; worst = -1.0
            for k in range(16):                     # OBBT, verified and rounded outward to 2^-30
                for sgn in (1, -1):
                    c = [0] * NV; c[k] = sgn; st, val = X.solve(c)
                    if st == 'empty': status = 'empty'; break
                    if st == 'fail': status = 'FAIL obbt'; break
                    if sgn == 1: X.ub[k] = min(X.ub[k], Fr(math.ceil(val * 2**30), 2**30))
                    else: X.lb[k] = max(X.lb[k], Fr(math.floor(-val * 2**30), 2**30))
                    if X.lb[k] > X.ub[k]: status = 'empty'; break
                if status != 'ok': break
            if status == 'ok':
                for ci, cvec in enumerate(C_int):
                    c = [0] * NV
                    for k in range(10): c[k] = int(cvec[k])
                    st, val = X.solve(c)
                    if st == 'empty': status = 'empty'; break
                    if st == 'fail': status = 'FAIL lp'; break
                    worst = max(worst, float(val - BETA[ci]))
                    if val > BETA[ci]: status = 'FAIL facet %d (%.3g)' % (ci, float(val - BETA[ci])); break
            if status == 'ok':
                c = [0] * NV; c[10] = 1; st, val = X.solve(c)
                if st == 'val' and val > RHO: status = 'FAIL rho'
                if st == 'fail': status = 'FAIL lp'
            f.write(json.dumps({'i': bi, 'status': status, 'worst_slack': worst, 'ncuts': len(X.cut_exact), 't': round(time.time() - t0, 2)}) + '\n'); f.flush()










