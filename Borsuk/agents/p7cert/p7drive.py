"""p7drive: configuration branch and bound for P7(r0) with the rigorous direction certifier p7cert (C).
Domain: s = 1 - q in [0, DMAX]^10 (DMAX >= (2 - 5 r0)/(3 r0 - 1), dyadic), cell of label 0.
Leaves: 'fund' (outside the S_4 fundamental domain: s_4 max inner, s_0 >= s_1, s_2 >= s_3),
        'r'    (exact rational proof that max_mu sum mu_i mu_j q_ij < r0 at q = 1 - s_lo, hence no configuration with r >= r0),
        'cert' (p7cert certified every direction patch).
The proxy (float, vertex-pair diameter + gradient) only decides when to try p7cert; it plays no role in rigour.
Usage: p7drive.py R0 OUTPREFIX NPROC [MAXNODES]"""
import os, sys, json, time, math, itertools, subprocess, numpy as np
from fractions import Fraction as Fr
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import cell_data_s
R0S = sys.argv[1]; r0 = float(R0S); r0F = Fr(R0S); out = sys.argv[2]; NPROC = int(sys.argv[3]); MAXN = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 7
dm = (2 - 5 * r0F) / (3 * r0F - 1)
DMAX = math.ceil(dm * 2 ** 20) / 2 ** 20           # dyadic, >= exact bound
assert Fr(DMAX) >= dm
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
SUBS = np.array(list(itertools.product((0, 1), repeat=4)), float)
def Dvert(s):
    E, M, eps, lam, r = cell_data_s(s)
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(np.maximum(c * c + (1 - r) * Qs, 0))); A = tau[:, None] * SUBS
    Dif = A[:, None, :] - A[None, :, :]
    return math.sqrt(max(np.max(np.einsum('abi,ij,abj->ab', Dif, M, Dif)), 0))
def pairvals(s):
    E, M, eps, lam, r = cell_data_s(s)
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(np.maximum(c * c + (1 - r) * Qs, 0))); A = tau[:, None] * SUBS
    Dif = A[:, None, :] - A[None, :, :]
    return np.sqrt(np.maximum(np.einsum('abi,ij,abj->ab', Dif, M, Dif), 0))
def grad(s, hh=1e-6):
    """proxy: max over vertex pairs of value + |gradient| . h  (returns value and gradient of the maximiser of that)"""
    V0 = pairvals(s); G = np.zeros((10,) + V0.shape)
    for k in range(10):
        e = np.zeros(10); e[k] = hh; G[k] = (pairvals(s + e) - pairvals(s - e)) / (2 * hh)
    return V0, G
def fund_ok(lo, hi):
    for k in (5, 6, 7, 8, 9):
        if hi[4] < lo[k]: return False
    return not (hi[0] < lo[1] or hi[2] < lo[3])
def r_prune(lo):
    """exact: R(q) <= -b'A^{-1}b/2 if A = V'QV < 0 (V = [e_i - e_5]); returns True if that bound < r0"""
    Q = [[Fr(0)] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(PAIRS): Q[i][j] = Q[j][i] = 1 - Fr(lo[k])
    A = [[Q[i][j] - Q[i][4] - Q[4][j] + Q[4][4] for j in range(4)] for i in range(4)]
    b = [Q[i][4] - Q[4][4] for i in range(4)]
    N = [[-A[i][j] for j in range(4)] for i in range(4)]       # must be positive definite: exact LDL'
    L = [[Fr(0)] * 4 for _ in range(4)]; D = [Fr(0)] * 4
    for j in range(4):
        D[j] = N[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j))
        if D[j] <= 0: return False
        for i in range(j + 1, 4): L[i][j] = (N[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    # solve N y = b ;  value = b'N^{-1}b / 2  (= -b'A^{-1}b/2)
    z = [Fr(0)] * 4
    for i in range(4): z[i] = b[i] - sum(L[i][k] * z[k] for k in range(i))
    val = sum(z[i] * z[i] / D[i] for i in range(4)) / 2
    return val < r0F
def run_cert(boxes):
    inp = '%s %r %d %d %d\n' % (R0S, 1.0 / 512, MAXP, 1, len(boxes)) + '\n'.join(' '.join(repr(v) for v in list(lo) + list(hi)) for lo, hi in boxes) + '\n'
    res = subprocess.run([os.environ.get('P7CERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7cert')], input=inp, capture_output=True, text=True).stdout.strip().split('\n')
    outl = []; extra = []
    for ln in res:
        if ln.startswith('box'): outl.append((ln.split(), extra)); extra = []
        else: extra.append(ln.strip())
    return outl
log = open(out + '.jsonl', 'w'); flog = open(out + '.fail.jsonl', 'w'); t0 = time.time()
MAXP = int(sys.argv[5]) if len(sys.argv) > 5 else 60000
PROXT = float(sys.argv[6]) if len(sys.argv) > 6 else 0.98
gen = [(tuple([0.0] * 10), tuple([DMAX] * 10))]; nodes = 0; stats = dict(fund=0, r=0, cert=0, split_proxy=0, split_fail=0); patches = 0; worst_ok = -1
while gen and nodes < MAXN:
    nxt = []; tocert = []
    for lo, hi in gen:
        nodes += 1
        if not fund_ok(lo, hi): stats['fund'] += 1; log.write(json.dumps(dict(lo=lo, hi=hi, leaf='fund')) + '\n'); continue
        if r_prune(lo): stats['r'] += 1; log.write(json.dumps(dict(lo=lo, hi=hi, leaf='r')) + '\n'); continue
        c = (np.array(lo) + np.array(hi)) / 2; h = (np.array(hi) - np.array(lo)) / 2
        try:
            V0, G = grad(c); P = V0 + np.einsum('kab,k->ab', np.abs(G), h); ia = np.unravel_index(np.argmax(P), P.shape); f0 = P[ia] - np.abs(G[(slice(None),) + ia]) @ h; g = G[(slice(None),) + ia]
        except Exception: f0, g = 9.0, np.ones(10)
        if f0 + np.abs(g) @ h + 0.3 * (h @ h) >= PROXT:
            stats['split_proxy'] += 1; k = int(np.argmax(np.abs(g) * h + 1e-3 * h))
            m = (lo[k] + hi[k]) / 2; nxt.append((lo, hi[:k] + (m,) + hi[k + 1:])); nxt.append((lo[:k] + (m,) + lo[k + 1:], hi)); continue
        tocert.append((lo, hi, g, h))
    if tocert:
        chunks = [tocert[i::NPROC] for i in range(NPROC)]
        with ThreadPoolExecutor(NPROC) as ex:
            results = list(ex.map(lambda ch: (ch, run_cert([(a, b) for a, b, _, _ in ch])) if ch else (ch, []), chunks))
        for ch, res in results:
            for (lo, hi, g, h), (rr, ex) in zip(ch, res):
                ok = len(rr) > 2 and rr[2] == '1'
                if ok:
                    stats['cert'] += 1; patches += int(rr[3]); log.write(json.dumps(dict(lo=lo, hi=hi, leaf='cert', res=' '.join(rr))) + '\n')
                else:
                    stats['split_fail'] += 1; k = int(np.argmax(np.abs(g) * h + 1e-3 * h)); m = (lo[k] + hi[k]) / 2
                    flog.write(json.dumps(dict(lo=lo, hi=hi, res=' '.join(rr), info=ex)) + '\n'); flog.flush()
                    nxt.append((lo, hi[:k] + (m,) + hi[k + 1:])); nxt.append((lo[:k] + (m,) + lo[k + 1:], hi))
    log.flush()
    print('gen done: nodes', nodes, stats, 'patches', patches, 'next', len(nxt), 'elapsed %.0f' % (time.time() - t0), flush=True)
    gen = nxt
print('FINISHED' if not gen else 'STOPPED', 'r0', R0S, 'DMAX', DMAX, 'nodes', nodes, stats, 'patches', patches, 'elapsed %.0f' % (time.time() - t0), flush=True)
