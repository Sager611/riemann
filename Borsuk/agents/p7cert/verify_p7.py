"""verify_p7: independent check of a p7drive run (P7 certificate for r >= r0).
1. DMAX >= (2 - 5 r0)/(3 r0 - 1) exactly (edge lemma: every admissible configuration has s_ij = 1 - e_ij^2 in [0, DMAX]).
2. The leaves partition the root box [0, DMAX]^10 (recursive midpoint-split reconstruction, exact dyadic arithmetic).
3. 'fund' leaves lie outside the S_4 fundamental domain (exact float comparisons).
4. 'r' leaves: exact rational proof that max_mu sum_{i<j} mu_i mu_j q_ij < r0 at q = 1 - s_lo.
5. 'cert' leaves: p7cert (interval arithmetic) is re-run and must print ok = 1.
Usage: verify_p7.py R0 LEAVES.jsonl [NPROC]"""
import os, sys, json, math, subprocess
from fractions import Fraction as Fr
from concurrent.futures import ThreadPoolExecutor
R0S = sys.argv[1]; r0F = Fr(R0S); leaves = [json.loads(l) for l in open(sys.argv[2])]; NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 1
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
dm = (2 - 5 * r0F) / (3 * r0F - 1)
DMAX = max(max(l['hi']) for l in leaves)
assert Fr(DMAX) >= dm, 'DMAX too small'
assert all(min(l['lo']) >= 0 for l in leaves)
print('1. DMAX', DMAX, '>= (2 - 5 r0)/(3 r0 - 1) =', float(dm), 'OK')
# 2. partition check
boxes = [(tuple(Fr(v) for v in l['lo']), tuple(Fr(v) for v in l['hi'])) for l in leaves]
root = (tuple([Fr(0)] * 10), tuple([Fr(DMAX)] * 10))
sys.setrecursionlimit(100000)
def part(box, idx):
    lo, hi = box
    if len(idx) == 1 and boxes[idx[0]] == box: return 1
    if not idx: raise AssertionError('uncovered box %s' % (box,))
    for k in range(10):
        m = (lo[k] + hi[k]) / 2; L = []; R = []; ok = True
        for i in idx:
            blo, bhi = boxes[i]
            if bhi[k] <= m: L.append(i)
            elif blo[k] >= m: R.append(i)
            else: ok = False; break
        if ok:
            return part((lo, hi[:k] + (m,) + hi[k + 1:]), L) + part((lo[:k] + (m,) + lo[k + 1:], hi), R)
    raise AssertionError('no separating midpoint at %s with %d leaves' % (box, len(idx)))
# every leaf must be inside the root
for b in boxes:
    assert all(0 <= b[0][k] < b[1][k] <= DMAX for k in range(10))
n = part(root, list(range(len(boxes))))
assert n == len(boxes)
print('2. partition of the root box by', n, 'leaves: OK')
# 3. fundamental domain leaves
def fund_out(lo, hi):
    return any(hi[4] < lo[k] for k in (5, 6, 7, 8, 9)) or hi[0] < lo[1] or hi[2] < lo[3]
nf = 0
for l in leaves:
    if l['leaf'] == 'fund': assert fund_out(l['lo'], l['hi']); nf += 1
print('3. fundamental-domain leaves:', nf, 'OK')
# 4. r leaves (exact)
def r_bound(lo):
    Q = [[Fr(0)] * 5 for _ in range(5)]
    for k, (i, j) in enumerate(PAIRS): Q[i][j] = Q[j][i] = 1 - Fr(lo[k])
    A = [[Q[i][j] - Q[i][4] - Q[4][j] + Q[4][4] for j in range(4)] for i in range(4)]
    b = [Q[i][4] - Q[4][4] for i in range(4)]
    N = [[-A[i][j] for j in range(4)] for i in range(4)]
    L = [[Fr(0)] * 4 for _ in range(4)]; D = [Fr(0)] * 4
    for j in range(4):
        D[j] = N[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j))
        if D[j] <= 0: return None
        for i in range(j + 1, 4): L[i][j] = (N[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    z = [Fr(0)] * 4
    for i in range(4): z[i] = b[i] - sum(L[i][k] * z[k] for k in range(i))
    return sum(z[i] * z[i] / D[i] for i in range(4)) / 2
nr = 0
for l in leaves:
    if l['leaf'] == 'r':
        v = r_bound(l['lo']); assert v is not None and v < r0F, l; nr += 1
print('4. r-pruned leaves:', nr, 'OK (exact rational)')
# 5. certified leaves
cert = [l for l in leaves if l['leaf'] == 'cert']
def run(ch):
    if not ch: return []
    inp = '%s %r %d %d %d\n' % (R0S, 1.0 / 512, 400000, 0, len(ch)) + '\n'.join(' '.join(repr(v) for v in l['lo'] + l['hi']) for l in ch) + '\n'
    out = subprocess.run([os.environ.get('P7CERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7cert')], input=inp, capture_output=True, text=True).stdout.strip().split('\n')
    return [ln for ln in out if ln.startswith('box')]
chunks = [cert[i::NPROC] for i in range(NPROC)]
with ThreadPoolExecutor(NPROC) as ex: res = list(ex.map(run, chunks))
ok = 0; patches = 0
for ch, rr in zip(chunks, res):
    assert len(rr) == len(ch)
    for l, ln in zip(ch, rr):
        f = ln.split(); assert f[2] == '1', ('NOT CERTIFIED', l, ln); ok += 1; patches += int(f[3])
print('5. certified leaves re-run:', ok, 'OK, direction patches', patches)
print('ALL CHECKS PASSED: P7(r0) for r0 =', R0S, '(cells of the contact configuration have diameter < 1)')
