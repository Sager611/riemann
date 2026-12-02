#!/usr/bin/env python3
"""Rank screen (exact): iota(H) = max over vertex sets Y with alpha(H[Y]) <= 2 of
   chi(H[Y]) + #(co-components of H[Y] that are non-adjacent pairs).
In an injective realisation in R^n, M = J − D has pos(M) <= n + 1 (Theorem A′ setup), M is block diagonal over the
co-components of Y (cross pairs are unit), a non-adjacent pair block [[1,m],[m,1]] (0 <= m < 1) is positive definite, and
pos(M[C]) >= chi(H[C]) for alpha <= 2 blocks (Theorem A′).  So iota(H) >= n + 2 excludes H from R^n.
Also reports: max co-matching set size (PD principal submatrix, must be <= n + 1).
Usage: iota.py GRAPH.jsonl TRIAL"""
import sys, json, itertools
fn, T = sys.argv[1], int(sys.argv[2])
rec = [json.loads(l) for l in open(fn)][T]
if 'S' in rec and 'edges' not in rec:
    N = rec['N']; S = set(rec['S']) | {N - s for s in rec['S']}
    E = [(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in S]
else:
    E = [tuple(e) for e in rec['edges']]; N = rec.get('nv') or len(rec['verts'])
adj = [0] * N
for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
non = [((1 << N) - 1) & ~adj[i] & ~(1 << i) for i in range(N)]
from functools import lru_cache
def chi_alpha2(Y):
    # for alpha <= 2: chi = |Y| - nu(complement on Y)
    vs = Y
    @lru_cache(None)
    def nu(mask):
        if not mask: return 0
        i = (mask & -mask).bit_length() - 1; rest = mask & ~(1 << i)
        best = nu(rest); m = rest & non[i]
        while m:
            low = m & -m; j = low.bit_length() - 1; m ^= low
            best = max(best, 1 + nu(rest & ~(1 << j)))
        return best
    msk = sum(1 << v for v in vs)
    return len(vs) - nu(msk)
def cocomp_pairs(Y):
    ys = set(Y); cnt = 0; seen = set()
    for v in Y:
        if v in seen: continue
        comp = {v}; st = [v]
        while st:
            x = st.pop()
            for u in ys:
                if u not in comp and (non[x] >> u & 1): comp.add(u); st.append(u)
        seen |= comp
        if len(comp) == 2: cnt += 1
    return cnt
best = (0, None); count = 0
def rec_(Y, start, indep_pairs):
    global best, count
    count += 1
    if Y:
        val = chi_alpha2(tuple(Y)) + cocomp_pairs(Y)
        if val > best[0]: best = (val, list(Y))
    for v in range(start, N):
        # alpha <= 2 after adding v: no non-adjacent pair in Y that is also non-adjacent to v
        ok = True
        nv = [u for u in Y if non[v] >> u & 1]
        for a, b in itertools.combinations(nv, 2):
            if non[a] >> b & 1: ok = False; break
        if ok: rec_(Y + [v], v + 1, None)
rec_([], 0, None)
# max co-matching set
bestcm = 0
def rc(K, start, used):
    global bestcm
    bestcm = max(bestcm, len(K))
    for v in range(start, N):
        nn = [u for u in K if non[v] >> u & 1]
        if len(nn) > 1 or (nn and nn[0] in used): continue
        rc(K + [v], v + 1, used | ({v, nn[0]} if nn else set()))
rc([], 0, set())
print(json.dumps({'N': N, 'edges': len(E), 'alpha2_sets_enumerated': count, 'iota': best[0], 'iota_witness': best[1], 'max_comatching': bestcm}))
