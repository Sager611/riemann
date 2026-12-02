#!/usr/bin/env python3
"""Cohomological (Stiefel-Whitney) index lower bound for Hom(K2, H) (agent graph).
Free Z2-cell complex X = Hom(K2, H): cells (A, B), A, B nonempty, A x B ⊆ E, dim |A|+|B|-2, involution (A,B) <-> (B,A).
Smith-Gysin sequence 0 -> C*(X/Z2) -> C*(X) -> C*(X/Z2) -> 0 (GF(2)); its connecting map is cup product with w = w1.
w^k = d^k(1) is computed by lifting to orbit representatives, applying the cellular coboundary and descending.
If w^k is not a coboundary then h(X) >= k, hence ind Hom(K2, H) >= k (h <= ind).  Lemma T (agent n8): a diameter subgraph
in R^d has ind Hom(K2, H) <= d - 1; so w^d != 0 excludes H from R^d.
Usage: sw_index.py GRAPH.json[l] TRIAL K   (tests w^1..w^K; GRAPH: jsonl with 'edges' (+ 'verts' or 'nv'))"""
import sys, json, itertools, time
t0 = time.time()
fn, T, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [json.loads(l) for l in open(fn)][T]
N = rec.get('nv') or (len(rec['verts']) if 'verts' in rec else 1 + max(max(e) for e in rec['edges']))
E = [tuple(e) for e in rec['edges']]
nb = [0] * N
for a, b in E: nb[a] |= 1 << b; nb[b] |= 1 << a
FULL = (1 << N) - 1
# enumerate cells (A, B) with |A| + |B| <= K + 2
cells = [dict() for _ in range(K + 1)]     # dim -> {(A, B): index}
lists = [[] for _ in range(K + 1)]
frontier = [(0, FULL, -1)]
while frontier:
    new = []
    for mask, c, last in frontier:
        if mask:
            a = bin(mask).count('1')
            cl = [v for v in range(N) if c >> v & 1]
            for b in range(1, K + 3 - a):
                for Bt in itertools.combinations(cl, b):
                    Bm = sum(1 << v for v in Bt); dmn = a + b - 2
                    key = (mask, Bm); cells[dmn][key] = len(lists[dmn]); lists[dmn].append(key)
        if bin(mask).count('1') >= K + 1: continue
        for v in range(last + 1, N):
            c2 = c & nb[v]
            if c2 == 0: continue
            new.append((mask | (1 << v), c2, v))
    frontier = new
sizes = [len(l) for l in lists]
def bits(m):
    out = []
    while m:
        low = m & -m; out.append(low); m ^= low
    return out
def facets(A, B):
    out = []
    if A & (A - 1):
        for x in bits(A): out.append((A ^ x, B))
    if B & (B - 1):
        for x in bits(B): out.append((A, B ^ x))
    return out
# quotient indexing: representative = (A, B) with A < B
qidx = []
for k in range(K + 1):
    q = {}; 
    for key in lists[k]:
        A, B = key
        if A < B: q[key] = len(q)
    qidx.append(q)
def qid(k, A, B):
    return qidx[k][(A, B)] if A < B else qidx[k][(B, A)]
# Smith iteration
z = set(range(len(qidx[0])))   # z_0 = 1 on all quotient 0-cells (support set)
res = {'n_vertices': N, 'n_edges': len(E), 'cells_by_dim': sizes}
for k in range(K):
    # lift: phi(sigma) = z(qbar sigma) if sigma is a representative (A < B)
    znext = {}
    consistent = True
    for key in lists[k + 1]:
        A, B = key
        s = 0
        for (fa, fb) in facets(A, B):
            if fa < fb and qidx[k][(fa, fb)] in z: s ^= 1
        q = qid(k + 1, A, B)
        if q in znext and znext[q] != s: consistent = False
        znext[q] = s
    z = {q for q, s in znext.items() if s}
    res['w^%d_support' % (k + 1)] = len(z); res['consistent_%d' % (k + 1)] = consistent
# is z (degree K) a coboundary of C^(K-1)(X/Z2)?  column reduction over GF(2)
rows_of_col = {}
for key in lists[K]:
    A, B = key
    if not A < B: continue
    r = qidx[K][key]
    for (fa, fb) in facets(A, B):
        c = qid(K - 1, fa, fb)
        rows_of_col.setdefault(c, set()).symmetric_difference_update({r})
pivot = {}   # low row -> reduced column (set)
for c in sorted(rows_of_col):
    col = rows_of_col[c]
    while col:
        low = max(col)
        if low in pivot: col = col ^ pivot[low]
        else: pivot[low] = col; break
zz = set(z)
while zz:
    low = max(zz)
    if low in pivot: zz = zz ^ pivot[low]
    else: break
res['K'] = K; res['w^K_nonzero'] = bool(zz); res['rank_delta'] = len(pivot); res['sec'] = round(time.time() - t0, 1)
print(json.dumps(res))
