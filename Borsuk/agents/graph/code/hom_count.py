#!/usr/bin/env python3
"""Count cells (A, B) of Hom(K2, H): A, B nonempty, A x B ⊆ E (complete bipartite), dimension |A|+|B|-2, up to MAXDIM.
Usage: hom_count.py critsub.jsonl TRIAL MAXDIM"""
import sys, json, itertools
fn, T, MD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [json.loads(l) for l in open(fn)][T]
N = len(rec['verts']); E = [tuple(e) for e in rec['edges']]
nb = [0] * N
for a, b in E: nb[a] |= 1 << b; nb[b] |= 1 << a
FULL = (1 << N) - 1
counts = [0] * (MD + 1)
# enumerate A with common neighbourhood C(A) (nonempty), |A| <= MD + 1; then B ⊆ C(A), |B| = 1..MD + 2 - |A|
frontier = [(0, FULL, -1)]; allA = []
while frontier:
    new = []
    for mask, c, last in frontier:
        if mask: allA.append((mask, c))
        if bin(mask).count('1') >= MD + 1: continue
        for v in range(last + 1, N):
            c2 = c & nb[v]
            if c2 == 0: continue
            new.append((mask | (1 << v), c2, v))
    frontier = new
from math import comb
for A, c in allA:
    a = bin(A).count('1'); m = bin(c).count('1')
    for b in range(1, MD + 3 - a):
        counts[a + b - 2] += comb(m, b)
print(json.dumps({'trial': T, 'hom_cells_by_dim': counts}))
