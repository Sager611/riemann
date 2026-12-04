"""sdpcert.py (agent geo5): EXACT dimension-free non-realisability certificates for a list-colour constraint system at threshold T.
Branch and bound over boxes of contact weights (lam_a in [l_a, u_a], sum lam = 1) and radius r in [r1, r2]; each leaf box gets
rational Farkas multipliers for the Gram relaxation (all constraints are linear in the Gram matrix G of (p_0..p_4, x_1..x_k) and
rho = r):
  (E_a) G_aa - rho = 0;  (P_v) G_vv - rho <= 0;  (R1) r1 - rho <= 0;  (R2) rho - r2 <= 0;
  (B_j+-) +-sum_a c_a G_aj - eta <= 0 with c = box centre, eta = r2 * sum_a h_a (h = half widths): valid for every lam in the box,
          since sum_a lam_a G_aj = 0 and |G_aj| <= sqrt(G_aa G_jj) <= r2;
  (D_uw) |u - w|^2 <= 1 (all pairs);  (S_ab) |p_a - p_b|^2 >= 1/4 (contacts, five clusters);
  (F) |x_i - x_j|^2 >= T^2 (edges), |x_i - p_a|^2 >= T^2 (far relations).
Certificate: mu >= 0 (inequalities), nu free (equalities) with M = sum mu_i A_i PSD, kappa = sum mu_i c_i = 0 and
beta = sum mu_i b_i < 0 (for a feasible point 0 >= sum mu_i(<A_i,G> + c_i rho - b_i) = <M,G> - beta >= -beta > 0).
Input lemma (proved in NOTE.md): lam_a <= 1 - 2r <= 0.4 for r >= 0.3, so the initial weight box is [0, 2/5]^5.
Usage: sdpcert.py SYSFILE IDX T_NUM T_DEN OUT.json [R1 R2] [MAXBOX]"""
import sys, json, time
import numpy as np
import cvxpy as cp
from fractions import Fraction as Fr


def build(rec, l, u, r1, r2, T2):
    """exact constraint list: (name, A {(i,j): Fraction} upper-triangular incl. diag (i<=j), c, b, kind)"""
    k = rec['k']; n = 5 + k; out = []
    def d2(p, q):
        return {(p, p): Fr(1), (q, q): Fr(1), (min(p, q), max(p, q)): Fr(-2)}
    def neg(A): return {key: -v for key, v in A.items()}
    for a in range(5): out.append(('E%d' % a, {(a, a): Fr(1)}, Fr(-1), Fr(0), 'eq'))
    for v in range(5, n): out.append(('P%d' % v, {(v, v): Fr(1)}, Fr(-1), Fr(0), 'le'))
    out.append(('R1', {}, Fr(-1), -r1, 'le')); out.append(('R2', {}, Fr(1), r2, 'le'))
    cen = [(l[a] + u[a]) / 2 for a in range(5)]; eta = r2 * sum((u[a] - l[a]) / 2 for a in range(5))
    for j in range(n):
        A = {}
        for a in range(5):
            key = (min(a, j), max(a, j)); A[key] = A.get(key, Fr(0)) + (cen[a] if a != j else cen[a])
        # note: for a == j the entry is G_jj with coefficient cen[j] (diagonal), else off-diagonal G_aj (counted once, symmetric)
        out.append(('B%d+' % j, A, Fr(0), eta, 'le')); out.append(('B%d-' % j, neg(A), Fr(0), eta, 'le'))
    for p in range(n):
        for q in range(p + 1, n): out.append(('D%d_%d' % (p, q), d2(p, q), Fr(0), Fr(1), 'le'))
    for a in range(5):
        for b in range(a + 1, 5): out.append(('S%d_%d' % (a, b), neg(d2(a, b)), Fr(0), Fr(-1, 4), 'le'))
    for i, j in rec['edges']: out.append(('Fe%d_%d' % (i, j), neg(d2(5 + i, 5 + j)), Fr(0), -T2, 'le'))
    for i in range(k):
        for a in rec['F'][i]: out.append(('Ff%d_%d' % (i, a), neg(d2(5 + i, a)), Fr(0), -T2, 'le'))
    return out


def sym_float(A, n):
    """<A, G> with A given on upper triangle: off-diagonal coefficient v multiplies G_ij once (G symmetric) -> matrix v/2 at (i,j),(j,i)"""
    M = np.zeros((n, n))
    for (i, j), v in A.items():
        if i == j: M[i, i] += float(v)
        else: M[i, j] += float(v) / 2; M[j, i] += float(v) / 2
    return M


def dual_solve(cons, n):
    m = len(cons); mu = cp.Variable(m)
    Ms = [sym_float(c[1], n) for c in cons]
    M = sum(mu[i] * Ms[i] for i in range(m) if np.any(Ms[i]))
    kap = sum(mu[i] * float(cons[i][2]) for i in range(m) if cons[i][2] != 0)
    beta = sum(mu[i] * float(cons[i][3]) for i in range(m) if cons[i][3] != 0)
    cc = [M >> 0, kap == 0, cp.norm1(mu) <= 1] + [mu[i] >= 0 for i in range(m) if cons[i][4] == 'le']
    prob = cp.Problem(cp.Maximize(-beta), cc)
    try: prob.solve(solver='CLARABEL')
    except Exception: return None, None
    if mu.value is None or prob.status not in ('optimal', 'optimal_inaccurate'): return None, None
    return float(prob.value), mu.value


def exact_eval(cons, n, q):
    M = [[Fr(0)] * n for _ in range(n)]; kap = Fr(0); beta = Fr(0)
    for (name, A, c, b, kind), x in zip(cons, q):
        if x == 0: continue
        for (i, j), v in A.items():
            if i == j: M[i][i] += x * v
            else: M[i][j] += x * v / 2; M[j][i] += x * v / 2
        kap += x * c; beta += x * b
    return M, kap, beta


def is_pd(M):
    n = len(M); A = [row[:] for row in M]
    for i in range(n):
        if A[i][i] <= 0: return False
        for j in range(i + 1, n):
            if A[j][i] != 0:
                f = A[j][i] / A[i][i]
                for l in range(i, n): A[j][l] -= f * A[i][l]
    return True


def certify_box(cons, n, den=2 ** 40):
    val, muv = dual_solve(cons, n)
    if val is None or val <= 1e-9: return None, val
    idx = {c[0]: i for i, c in enumerate(cons)}
    q = []
    for i, c in enumerate(cons):
        x = Fr(int(round(muv[i] * den)), den)
        if c[4] == 'le' and x < 0: x = Fr(0)
        q.append(x)
    M, kap, beta = exact_eval(cons, n, q)
    # kappa repair
    if kap > 0: q[idx['R1']] += kap
    elif kap < 0: q[idx['R2']] += -kap
    M, kap, beta = exact_eval(cons, n, q)
    # PD repair: diagonal shift delta via P_v (points) and E_a (contacts), paid by R2
    ev = np.linalg.eigvalsh(np.array([[float(x) for x in row] for row in M]))
    delta = Fr(max(0.0, -ev.min()) * 1.01 + 1e-11).limit_denominator(10 ** 14) + Fr(1, 10 ** 12)
    for a in range(5): q[idx['E%d' % a]] += delta
    for v in range(5, n): q[idx['P%d' % v]] += delta
    q[idx['R2']] += n * delta
    M, kap, beta = exact_eval(cons, n, q)
    ok = kap == 0 and beta < 0 and is_pd(M)
    return (q if ok else None), val


def run(rec, T2, R1, R2, maxbox, log=True):
    k = rec['k']; n = 5 + k
    l0 = [Fr(0)] * 5; u0 = [Fr(2, 5)] * 5
    stack = [(l0, u0, R1, R2, 0)]; leaves = []; nbox = 0; t0 = time.time(); worst = None
    while stack:
        l, u, r1, r2, depth = stack.pop()
        if sum(l) > 1 or sum(u) < 1: continue
        nbox += 1
        if nbox > maxbox: return None, nbox, 'MAXBOX'
        cons = build(rec, l, u, r1, r2, T2)
        q, val = certify_box(cons, n)
        if q is not None:
            leaves.append({'l': [str(x) for x in l], 'u': [str(x) for x in u], 'r1': str(r1), 'r2': str(r2),
                           'mult': {cons[i][0]: str(q[i]) for i in range(len(q)) if q[i] != 0}})
            continue
        # split widest dimension (r width weighted x4)
        w = [u[a] - l[a] for a in range(5)] + [(r2 - r1) * 4]
        d = max(range(6), key=lambda i: w[i])
        if d < 5:
            mid = (l[d] + u[d]) / 2
            stack.append((l, u[:d] + [mid] + u[d + 1:], r1, r2, depth + 1)); stack.append((l[:d] + [mid] + l[d + 1:], u, r1, r2, depth + 1))
        else:
            mid = (r1 + r2) / 2
            stack.append((l, u, r1, mid, depth + 1)); stack.append((l, u, mid, r2, depth + 1))
        if log and nbox % 200 == 0: print('boxes', nbox, 'leaves', len(leaves), 'stack', len(stack), 'depth', depth, '%.0fs' % (time.time() - t0), flush=True)
    return leaves, nbox, 'DONE'


if __name__ == '__main__':
    fn, idx, tn, td, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    R1 = Fr(sys.argv[6]) if len(sys.argv) > 6 else Fr(3042, 10000); R2 = Fr(sys.argv[7]) if len(sys.argv) > 7 else Fr(3745, 10000)
    maxbox = int(sys.argv[8]) if len(sys.argv) > 8 else 20000
    R = [json.loads(x) for x in open(fn)]
    rec = [x for x in R if x.get('idx', None) == idx][0] if 'idx' in R[0] else R[idx]
    T2 = Fr(tn, td) ** 2
    t0 = time.time(); leaves, nbox, st = run(rec, T2, R1, R2, maxbox)
    res = {'system': {'k': rec['k'], 'edges': rec['edges'], 'F': rec['F']}, 'T': '%d/%d' % (tn, td), 'R1': str(R1), 'R2': str(R2),
           'status': st, 'boxes': nbox, 'leaves': leaves, 'lam_box0': ['0', '2/5']}
    json.dump(res, open(out, 'w'))
    print(st, 'boxes', nbox, 'leaves', None if leaves is None else len(leaves), '%.0fs' % (time.time() - t0))

