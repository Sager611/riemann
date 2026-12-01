"""Non-rigorous prototype: estimate the number of configuration boxes needed at r0 with a linearised
interval proxy for the inflated a-coordinate body (vertex enumeration).  Usage: proto_bnb.py R0 MAXBOX"""
import sys, itertools, numpy as np
r0 = float(sys.argv[1]); MAXB = int(sys.argv[2]); SAFE = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
PAIRS = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
dmax = (2 - 5 * r0) / (3 * r0 - 1)
SUBS = [np.array(S, float) for S in itertools.product((0, 1), repeat=4)]
def data(s):
    q = 1 - s; Q = np.zeros((5, 5))
    for k, (i, j) in enumerate(PAIRS): Q[i, j] = Q[j, i] = q[k]
    E = np.array([[(Q[0, j] + Q[0, k] - Q[j, k]) / 2 for k in range(1, 5)] for j in range(1, 5)])
    M = np.linalg.inv(E); eps = np.diag(E); lam = M @ eps / 2; r = lam @ eps / 2
    return M, lam, r
def jac(s, h=1e-6):
    M0, l0, r0_ = data(s); J = []
    for k in range(10):
        e = np.zeros(10); e[k] = h; M1, l1, r1 = data(s + e); J.append(((M1 - M0) / h, (l1 - l0) / h, (r1 - r0_) / h))
    return (M0, l0, r0_), J
def proxy(lo, hi):
    c = (lo + hi) / 2; w = (hi - lo) / 2
    (M, lam, r), J = jac(c)
    radM = sum(abs(J[k][0]) * w[k] for k in range(10)); radl = sum(abs(J[k][1]) * w[k] for k in range(10)); radr = sum(abs(J[k][2]) * w[k] for k in range(10))
    radM, radl, radr = SAFE * radM, SAFE * radl, SAFE * radr
    Mlo = M - radM; llo = lam + radl; rlo = r - radr
    V = []
    for al in SUBS:
        Qa = al @ Mlo @ al; cc = 1 - llo @ al
        disc = cc * cc + (1 - rlo) * Qa
        if disc < 0 or cc + np.sqrt(disc) <= 0: return 9.0
        t = (1 - rlo) / (cc + np.sqrt(disc)); V.append(t * al)
    best = 0
    for a in V:
        for b in V:
            d = a - b; v = d @ M @ d + np.abs(d) @ radM @ np.abs(d)
            best = max(best, v)
    return np.sqrt(best)
def rhi(lo):  # r is decreasing in s: max at s = lo (non-rigorous float here)
    return data(lo)[2]
def fund_ok(lo, hi):
    # s indices: 0:(0,1) 1:(0,2) 2:(0,3) 3:(0,4) 4:(1,2) 5:(1,3) 6:(1,4) 7:(2,3) 8:(2,4) 9:(3,4)
    for k in (5, 6, 7, 8, 9):
        if hi[4] < lo[k]: return False
    if hi[0] < lo[1] or hi[2] < lo[3]: return False
    return True
stack = [(np.zeros(10), np.full(10, dmax))]; n = acc = pruned_r = pruned_f = 0; worst = 0; minw = 1
while stack:
    lo, hi = stack.pop(); n += 1
    if n % 20000 == 0: print('progress', n, 'acc', acc, 'stack', len(stack), 'minw', minw, flush=True)
    if n > MAXB: print('MAXB reached'); break
    if not fund_ok(lo, hi): pruned_f += 1; continue
    if rhi(lo) < r0: pruned_r += 1; continue
    b = proxy(lo, hi)
    if b < 1: acc += 1; worst = max(worst, b); continue
    w = hi - lo; k = int(np.argmax(w)); minw = min(minw, w[k] / 2)
    m = (lo[k] + hi[k]) / 2
    h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
    stack.append((lo, h1)); stack.append((l2, hi))
print('r0', r0, 'dmax', dmax, 'boxes', n, 'accepted', acc, 'pruned_r', pruned_r, 'pruned_fund', pruned_f, 'worst accepted', worst, 'min width', minw)
