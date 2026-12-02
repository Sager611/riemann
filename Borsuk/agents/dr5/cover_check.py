"""cover_check: exact verification of the slice cover (agent dr5).  For one slice j and a range of sorted lambda-boxes (width 1/128):
rebuild the relaxation P_{B,j} with exact rational rows, generate cuts / OBBT bounds in floats (untrusted), accept each tightened bound only
after an exact safe dual bound, and prove for every box: P_{B,j} empty (phase-1 safe bound) or all facet claims c.s <= beta_c and
r <= rho_j of Q_j (qbuild) hold (safe dual bounds).  Trusted part: Fraction arithmetic in _bound/_rows.
Usage: cover_check.py T0 T1 AGG.npz I0 I1 OUT.jsonl"""
import sys, json, time, math, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
from slicelib import PR, kk, NV, zi, Gmat, psd_row
from covlib import face_qp
import os
LMIN = {'A': Fr(183, 2000), 'B': Fr(2, 27), 'C': Fr(2, 27), 'D1': Fr(55, 1000)}[os.environ.get('DR5_BAND', 'A')]; LMAX = Fr(1, 4); D = Fr(qbuild.D_NUM, 2 ** qbuild.D_EXP); R0 = Fr(3, 8); R1 = Fr(759, 2000); H2 = Fr(1, 256)
SMAX = Fr(92, 100)
if __name__ == '__main__':
    T0s, T1s = sys.argv[1], sys.argv[2]; T0, T1 = Fr(T0s), Fr(T1s); G = np.load(sys.argv[3]); I0, I1 = int(sys.argv[4]), int(sys.argv[5]); OUT = sys.argv[6]
    QD = qbuild.build(T0s, T1s, G); C_int, _ = qbuild.int_dirs()
    BETA = [Fr(float(v)) for v in QD['b'][:len(C_int)]]; RHO = Fr(QD['bounds'][10][1])
def boxes_exact(w):
    """sorted lambda boxes on the grid of width w (exact), same enumeration as covlib.sorted_boxes."""
    out = []; g0 = math.floor(LMIN / w); gmax = math.ceil(LMAX / w)
    grid = [w * k for k in range(g0, gmax + 1)]
    for l0 in grid:
        for l1 in [g for g in grid if g >= l0]:
            for l2 in [g for g in grid if g >= l1]:
                for l3 in [g for g in grid if g >= l2]:
                    lo = [max(l, LMIN) for l in (l0, l1, l2, l3)]; hi = [min(l + w, LMAX) for l in (l0, l1, l2, l3)]
                    if any(lo[a] > hi[a] for a in range(4)): continue
                    lo4 = max(1 - sum(hi), lo[3], LMIN); hi4 = min(1 - sum(lo), LMAX)
                    if lo4 > hi4: continue
                    out.append((lo + [lo4], hi + [hi4]))
    return out
def rows_exact(lb, ub, cuts):
    """inequality rows (R, H) and equality rows (Rq, Hq) of P_{B,j} as Fractions; variable box (lb, ub) for s, r, lam; z box from products."""
    R = []; H = []; Rq = []; Hq = []
    def z(): return [Fr(0)] * NV
    for a in range(5):
        row = z()
        for b in range(5):
            if b != a: row[zi(a, b)] = Fr(1)
        row[10] = Fr(2); row[11 + a] = Fr(1); Rq.append(row); Hq.append(Fr(1))
    row = z()
    for a in range(5): row[11 + a] = Fr(1)
    Rq.append(row); Hq.append(Fr(1))
    for a in range(5):
        for b in range(5):
            if b == a: continue
            k = kk(a, b); Z = zi(a, b); L = 11 + b; sl, sh = lb[k], ub[k]; ll, lh = lb[L], ub[L]
            r1 = z(); r1[k] = ll; r1[L] = sl; r1[Z] = Fr(-1); R.append(r1); H.append(ll * sl)
            r2 = z(); r2[k] = lh; r2[L] = sh; r2[Z] = Fr(-1); R.append(r2); H.append(lh * sh)
            r3 = z(); r3[k] = -lh; r3[L] = -sl; r3[Z] = Fr(1); R.append(r3); H.append(-lh * sl)
            r4 = z(); r4[k] = -ll; r4[L] = -sh; r4[Z] = Fr(1); R.append(r4); H.append(-ll * sh)
    row = z()
    for k in range(10): row[k] = Fr(-1)
    R.append(row); H.append(-D)
    for a in range(4):
        row = z(); row[11 + a] = Fr(1); row[12 + a] = Fr(-1); R.append(row); H.append(Fr(0))
    for kind, data in cuts:
        if kind == 'psd':
            v = [Fr(t) for t in data]; row = z()
            for k, (a, b) in enumerate(PR): row[k] = -v[a] * v[b]
            row[10] = -sum(v) ** 2; R.append(row); H.append(-sum(v[a] * v[b] for a, b in PR))
        else:   # eta: (m, mu) ; sum_k mu_k q_mk - sum mu_k mu_l q_kl >= 1/(256 hi_m^2), q = 1 - s
            m, mu = data; mu = [Fr(t) for t in mu]; assert sum(mu) == 1 and min(mu) >= 0
            T = [b for b in range(5) if b != m]; row = z(); const = Fr(0)
            for i, kq in enumerate(T): row[kk(m, kq)] += mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4): row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            R.append(row); H.append(const - H2 / ub[11 + m] ** 2)
    box = []
    for k in range(16): box.append((lb[k], ub[k]))
    for a in range(5):
        for b in range(5):
            if b == a: continue
            k = kk(a, b); L = 11 + b; pr_ = [lb[k] * lb[L], lb[k] * ub[L], ub[k] * lb[L], ub[k] * ub[L]]; box.append((min(pr_), max(pr_)))
    # box order must follow variable order: z indices 16.. in zi order
    zbox = [None] * 20
    for a in range(5):
        for b in range(5):
            if b == a: continue
            k = kk(a, b); L = 11 + b; pr_ = [lb[k] * lb[L], lb[k] * ub[L], ub[k] * lb[L], ub[k] * ub[L]]; zbox[zi(a, b) - 16] = (min(pr_), max(pr_))
    return R, H, Rq, Hq, box[:16] + zbox
def to_f(M): return np.array([[float(t) for t in r] for r in M]) if len(M) else np.zeros((0, NV))
def lp(c, R, H, Rq, Hq, box):
    return linprog(-np.array([float(t) for t in c]), A_ub=to_f(R), b_ub=np.array([float(t) for t in H]), A_eq=to_f(Rq), b_eq=np.array([float(t) for t in Hq]),
                   bounds=[(float(lo), float(hi)) for lo, hi in box], method='highs')
def bound_exact(c, R, H, Rq, Hq, box, res):
    y = -res.ineqlin.marginals; mu = -res.eqlin.marginals; e = list(c); bnd = Fr(0)
    for i in np.flatnonzero(y > 1e-14):
        yi = Fr(float(y[i])); bnd += yi * H[i]
        for k in range(NV):
            if R[i][k] != 0: e[k] -= yi * R[i][k]
    for i in np.flatnonzero(np.abs(mu) > 1e-14):
        mi = Fr(float(mu[i])); bnd += mi * Hq[i]
        for k in range(NV):
            if Rq[i][k] != 0: e[k] -= mi * Rq[i][k]
    for k in range(NV):
        lo, hi = box[k]; bnd += max(e[k] * lo, e[k] * hi)
    return bnd
def safe_max(c, R, H, Rq, Hq, box):
    """('val', exact upper bound) or ('empty', None) with an exact phase-1 proof."""
    res = lp(c, R, H, Rq, Hq, box)
    if res.status == 0: return 'val', bound_exact(c, R, H, Rq, Hq, box, res)
    assert res.status == 2, res.message
    # phase 1: variables (v, t): R v - t <= H, Rq v - t <= Hq, -Rq v - t <= -Hq, t in [0, 1]; max -t
    R1 = [r + [Fr(-1)] for r in R] + [r + [Fr(-1)] for r in Rq] + [[-x for x in r] + [Fr(-1)] for r in Rq]
    H1 = H + Hq + [-h for h in Hq]; box1 = box + [(Fr(0), Fr(10))]
    c1 = [Fr(0)] * NV + [Fr(-1)]
    res1 = linprog(-np.array([float(t) for t in c1]), A_ub=np.array([[float(t) for t in r] for r in R1]), b_ub=np.array([float(t) for t in H1]),
                   bounds=[(float(lo), float(hi)) for lo, hi in box1], method='highs')
    assert res1.status == 0, res1.message
    y = -res1.ineqlin.marginals; e = list(c1); bnd = Fr(0)
    for i in np.flatnonzero(y > 1e-14):
        yi = Fr(float(y[i])); bnd += yi * H1[i]
        for k in range(NV + 1):
            if R1[i][k] != 0: e[k] -= yi * R1[i][k]
    for k in range(NV + 1):
        lo, hi = box1[k]; bnd += max(e[k] * lo, e[k] * hi)
    assert bnd < 0, ('emptiness not proved', float(bnd))
    return 'empty', None
def gen_cuts(v, ub, cuts):
    """untrusted cut generation at a float point v (PSD eigenvector, eta nearest-point mu), appended as exact data."""
    added = 0
    w, V = np.linalg.eigh(Gmat(v))
    if w[0] < -1e-10: cuts.append(('psd', [Fr(float(t)) for t in np.round(V[:, 0] * 2**20) / 2**20])); added += 1
    s = v[:10]; q = 1 - s; Q = np.zeros((5, 5))
    for k_, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k_]
    for m in range(5):
        T = [b for b in range(5) if b != m]; d2, mu = face_qp(Q[m, T], Q[np.ix_(T, T)])
        if mu is None or float(ub[11 + m]) ** 2 * d2 >= 1 / 256 - 1e-12: continue
        mq = [Fr(int(round(t * 2**20)), 2**20) for t in mu]; i = int(np.argmax(mu)); mq[i] += 1 - sum(mq)
        if min(mq) < 0: continue
        cuts.append(('eta', (m, mq))); added += 1
    return added
if __name__ != '__main__': pass
else:
  boxes = boxes_exact(Fr(1, 128))
  with open(OUT, 'a') as f:
    for bi in range(I0, min(I1, len(boxes))):
        t0 = time.time(); blo, bhi = boxes[bi]
        lb = [Fr(0)] * 10 + [R0] + list(blo); ub = [SMAX] * 10 + [R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
        for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
        cuts = []; status = 'ok'; nlp = 0
        if any(lb[k] > ub[k] for k in range(16)):
            f.write(json.dumps({'i': bi, 'status': 'empty-trivial', 'nlp': 0, 't': round(time.time() - t0, 2)}) + '\n'); f.flush(); continue
        def solve(c, gen=True):
            global nlp
            for it in range(25):
                R, H, Rq, Hq, box = rows_exact(lb, ub, cuts); res = lp(c, R, H, Rq, Hq, box); nlp += 1
                if res.status != 0: return safe_max(c, R, H, Rq, Hq, box)
                if not gen or gen_cuts(res.x, ub, cuts) == 0: return 'val', bound_exact(c, R, H, Rq, Hq, box, res)
            R, H, Rq, Hq, box = rows_exact(lb, ub, cuts); return safe_max(c, R, H, Rq, Hq, box)
        # OBBT (one round over s, r, lam), each new bound verified exactly and rounded outward to 2^-30
        empty = False
        for k in range(16):
            for sgn in (1, -1):
                c = [Fr(0)] * NV; c[k] = Fr(sgn); st, val = solve(c)
                if st == 'empty': empty = True; break
                if sgn == 1: ub[k] = min(ub[k], Fr(math.ceil(val * 2**30), 2**30))        # val >= max v_k (exact)
                else: lb[k] = max(lb[k], Fr(math.floor(-val * 2**30), 2**30))      # val >= max(-v_k)
                if lb[k] > ub[k]: empty = True; break
            if empty: break
        if empty:
            f.write(json.dumps({'i': bi, 'status': 'empty', 'nlp': nlp, 't': round(time.time() - t0, 2)}) + '\n'); f.flush(); continue
        worst = -1.0
        for ci, cvec in enumerate(C_int):
            c = [Fr(0)] * NV
            for k in range(10): c[k] = Fr(int(cvec[k]))
            st, val = solve(c, gen=True)
            if st == 'empty': status = 'empty'; break
            slack = float(val - BETA[ci]); worst = max(worst, slack)
            if val > BETA[ci]: status = 'FAIL facet %d (%.3g)' % (ci, slack); break
        if status == 'ok':
            c = [Fr(0)] * NV; c[10] = Fr(1); st, val = solve(c, gen=True)
            if st == 'val' and val > RHO: status = 'FAIL rho'
        f.write(json.dumps({'i': bi, 'status': status, 'worst_slack': worst, 'nlp': nlp, 'ncuts': len(cuts), 't': round(time.time() - t0, 2)}) + '\n'); f.flush()








