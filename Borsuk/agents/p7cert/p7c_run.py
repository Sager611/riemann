"""Driver (search preview, float): configuration branch and bound with the proxy pre-filter (proto2) and the
direction certifier certify_box (p7c.py) as acceptance test.  Usage: p7c_run.py R0 OUTPREFIX [MAXBOX]"""
import sys, json, time, math, itertools, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import *
r0 = float(sys.argv[1]); out = sys.argv[2]; MAXB = int(sys.argv[3]) if len(sys.argv) > 3 else 100000
dmax = (2 - 5 * r0) / (3 * r0 - 1)
SUBS = np.array(list(itertools.product((0, 1), repeat=4)), float)
def Dvert(s):
    E, M, eps, lam, r = cell_data_s(s)
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(c * c + (1 - r) * Qs)); A = tau[:, None] * SUBS
    Dif = A[:, None, :] - A[None, :, :]
    return math.sqrt(np.max(np.einsum('abi,ij,abj->ab', Dif, M, Dif))), r
def grad(s, hh=1e-6):
    g = np.zeros(10)
    for k in range(10):
        e = np.zeros(10); e[k] = hh; g[k] = (Dvert(s + e)[0] - Dvert(s - e)[0]) / (2 * hh)
    return Dvert(s)[0], g
def fund_ok(lo, hi):
    for k in (5, 6, 7, 8, 9):
        if hi[4] < lo[k]: return False
    return not (hi[0] < lo[1] or hi[2] < lo[3])
stack = [(np.zeros(10), np.full(10, dmax))]; n = 0; acc = []; t0 = time.time(); stats = dict(fund=0, r=0, proxy_split=0, cert_fail=0)
log = open(out + '.log', 'w')
while stack:
    lo, hi = stack.pop(); n += 1
    if n > MAXB: print('MAXB'); break
    if not fund_ok(lo, hi): stats['fund'] += 1; continue
    if circ_r(lo) < r0: stats['r'] += 1; continue
    c = (lo + hi) / 2; h = (hi - lo) / 2
    f0, g = grad(c)
    split = False
    if f0 + np.abs(g) @ h + (h @ h) >= 1: stats['proxy_split'] += 1; split = True
    else:
        tb = time.time(); ok, npatch, worst, leaves = certify_box(lo, hi, r0)
        rec = dict(lo=lo.tolist(), hi=hi.tolist(), ok=ok, patches=npatch, worst=worst, sec=round(time.time() - tb, 1), proxy=f0 + np.abs(g) @ h)
        log.write(json.dumps(rec) + '\n'); log.flush()
        if ok: acc.append(rec)
        else: stats['cert_fail'] += 1; split = True
    if split:
        k = int(np.argmax(np.abs(g) * h + 1e-3 * h)); m = c[k]
        h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
        stack.append((lo, h1)); stack.append((l2, hi))
    if n % 20 == 0: print('n', n, 'accepted', len(acc), stats, 'elapsed %.0f' % (time.time() - t0), flush=True)
print('DONE r0', r0, 'nodes', n, 'accepted', len(acc), stats, 'patches', sum(a['patches'] for a in acc), 'elapsed %.0f' % (time.time() - t0), flush=True)
