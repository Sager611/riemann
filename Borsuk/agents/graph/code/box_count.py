#!/usr/bin/env python3
"""Count the simplices of the box complex B(H) (Matousek-Ziegler): A ⊎ B, A ∩ B = ∅, A × B ⊆ E, CN(A) ≠ ∅ ≠ CN(B)
(CN(∅) = V), by dimension (|A| + |B| − 1), up to MAXDIM.  Usage: box_count.py critsub.jsonl TRIAL MAXDIM"""
import sys, json, itertools
fn, T, MD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [json.loads(l) for l in open(fn)][T] if fn.endswith('.jsonl') and T >= 0 else json.loads(open(fn).readline())
N = len(rec['verts']); E = [tuple(e) for e in rec['edges']]
nb = [0] * N
for a, b in E: nb[a] |= 1 << b; nb[b] |= 1 << a
FULL = (1 << N) - 1
def cn(mask):
    c = FULL; m = mask
    while m:
        low = m & -m; c &= nb[low.bit_length() - 1]; m ^= low
    return c
counts = [0] * (MD + 1)
# enumerate A (as masks) with CN(A) != 0 and |A| <= MD+1 by DFS over vertices with pruning on common neighbourhood
def sets_with_cn(maxsize):
    out = {0: FULL}
    frontier = [(0, FULL, -1)]
    res = [(0, FULL)]
    while frontier:
        new = []
        for mask, c, last in frontier:
            if bin(mask).count('1') >= maxsize: continue
            for v in range(last + 1, N):
                c2 = c & nb[v]
                if c2 == 0: continue
                m2 = mask | (1 << v); res.append((m2, c2)); new.append((m2, c2, v))
        frontier = new
    return res
S = sets_with_cn(MD + 1)
print('sets with common neighbour (incl. empty):', len(S), flush=True)
for A, cA in S:
    a = bin(A).count('1')
    # B ⊆ CN(A) \ A, |B| <= MD + 1 - a, and CN(B) != 0 (automatic if A != 0 since A ⊆ CN(B))
    cand = cA & ~A
    cl = [v for v in range(N) if cand >> v & 1]
    for b in range(0, MD + 2 - a):
        if a + b == 0: continue
        if b == 0:
            counts[a - 1] += 1; continue
        for Bt in itertools.combinations(cl, b):
            if a == 0:
                mB = sum(1 << v for v in Bt)
                if cn(mB) == 0: continue
            counts[a + b - 1] += 1
print(json.dumps({'trial': T, 'simplices_by_dim': counts}))
