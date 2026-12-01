"""Non-rigorous prototype 2: box count for a FIRST-ORDER-TIGHT certifier.
Proxy bound for a box = D(centre) + sum_k |dD/ds_k| h_k (+ quadratic safety term), D = vertex-pair cell diameter
(no big ball), worst over cell 1 only (cell 1 = label 0; fundamental domain of S_4 on labels 1..4).
Usage: proto2.py R0 MAXBOX QUAD"""
import sys, itertools, numpy as np
r0 = float(sys.argv[1]); MAXB = int(sys.argv[2]); QUAD = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
PAIRS = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
dmax = (2 - 5 * r0) / (3 * r0 - 1)
SUBS = np.array(list(itertools.product((0, 1), repeat=4)), float)
def Emat(s):
    q = 1 - s; Q = np.zeros((5, 5))
    for k, (i, j) in enumerate(PAIRS): Q[i, j] = Q[j, i] = q[k]
    return np.array([[(Q[0, j] + Q[0, k] - Q[j, k]) / 2 for k in range(1, 5)] for j in range(1, 5)])
def D(s):
    E = Emat(s); M = np.linalg.inv(E); eps = np.diag(E); lam = M @ eps / 2; r = lam @ eps / 2
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(c * c + (1 - r) * Qs)); A = tau[:, None] * SUBS
    Dif = A[:, None, :] - A[None, :, :]
    return np.sqrt(np.max(np.einsum('abi,ij,abj->ab', Dif, M, Dif))), r
def grad(s, h=1e-6):
    f0 = D(s)[0]; g = np.zeros(10)
    for k in range(10):
        e = np.zeros(10); e[k] = h; g[k] = (D(s + e)[0] - D(s - e)[0]) / (2 * h)
    return f0, g
def fund_ok(lo, hi):
    for k in (5, 6, 7, 8, 9):
        if hi[4] < lo[k]: return False
    if hi[0] < lo[1] or hi[2] < lo[3]: return False
    return True
stack = [(np.zeros(10), np.full(10, dmax))]; n = acc = pr = pf = 0; worst = 0; minw = 1; depth_hist = {}
while stack:
    lo, hi = stack.pop(); n += 1
    if n % 5000 == 0: print('progress', n, 'acc', acc, 'stack', len(stack), 'minw', round(minw, 5), flush=True)
    if n > MAXB: print('MAXB reached'); break
    if not fund_ok(lo, hi): pf += 1; continue
    if D(lo)[1] < r0: pr += 1; continue
    c = (lo + hi) / 2; h = (hi - lo) / 2
    f0, g = grad(c)
    b = f0 + np.abs(g) @ h + QUAD * (h @ h)
    if b < 1: acc += 1; worst = max(worst, b); continue
    k = int(np.argmax(np.abs(g) * h + 1e-3 * h)); minw = min(minw, h[k])
    m = c[k]; h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
    stack.append((lo, h1)); stack.append((l2, hi))
print('r0', r0, 'dmax', round(dmax, 5), 'boxes', n, 'accepted', acc, 'pruned_r', pr, 'pruned_fund', pf, 'worst', round(worst, 5), 'min half-width', round(minw, 5))
