#!/usr/bin/env python3
"""Lemma P17-noid: in a realisation of P17 in R^4 (coincidences allowed), two non-adjacent vertices u, w cannot coincide.
If x_u = x_w, the 12 vertices of N(u) ∪ N(w) lie on the unit sphere around x_u with all distances <= 1, so after any further
identifications (a partition of them into independent sets) the image graph is a subgraph of the unit graph of a set of
diameter <= 1 on S^3_1 and must satisfy Kupavskii's Theorem 2: (2,2)-sparse, chi <= 4, any two odd cycles share a vertex.
This script enumerates all partitions of H12 = P17[N(0) ∪ N(3)] into independent sets and reports any partition whose image
satisfies all three conditions (none => the lemma holds, by arc-transitivity for every non-adjacent pair)."""
import itertools, json, sys
sys.setrecursionlimit(10000)
N = 17; QR = {1, 2, 4, 8, 9, 13, 15, 16}
adj = lambda a, b: ((b - a) % N) in QR
def nb(v): return {x for x in range(N) if x != v and adj(v, x)}
U = sorted(nb(0) | nb(3)); n = len(U)
A = [[adj(U[i], U[j]) and i != j for j in range(n)] for i in range(n)]
def image(classes):
    m = len(classes); E = set()
    for a in range(m):
        for b in range(a + 1, m):
            if any(A[i][j] for i in classes[a] for j in classes[b]): E.add((a, b))
    return m, E
def sparse22_ok(m, E):
    nbm = [0] * m
    for a, b in E: nbm[a] |= 1 << b; nbm[b] |= 1 << a
    for r in range(2, m + 1):
        for S in itertools.combinations(range(m), r):
            Sm = sum(1 << v for v in S)
            e = sum(bin(nbm[v] & Sm).count('1') for v in S) // 2
            if e > 2 * r - 2: return False
    return True
def chi_le4(m, E):
    nbr = [set() for _ in range(m)]
    for a, b in E: nbr[a].add(b); nbr[b].add(a)
    col = [-1] * m; order = sorted(range(m), key=lambda v: -len(nbr[v]))
    def bt(t):
        if t == m: return True
        v = order[t]; used = {col[u] for u in nbr[v] if col[u] >= 0}
        for c in range(4):
            if c not in used:
                col[v] = c
                if bt(t + 1): return True
        col[v] = -1; return False
    return bt(0)
def bip(m, E, S):
    nbr = {v: set() for v in S}
    for a, b in E:
        if a in S and b in S: nbr[a].add(b); nbr[b].add(a)
    col = {}
    for s0 in S:
        if s0 in col: continue
        col[s0] = 0; st = [s0]
        while st:
            x = st.pop()
            for y in nbr[x]:
                if y not in col: col[y] = 1 - col[x]; st.append(y)
                elif col[y] == col[x]: return False
    return True
def odd_meet(m, E):
    V = set(range(m))
    for r in range(3, m - 2):
        for S in itertools.combinations(range(m), r):
            if 0 not in S: continue
            Ss = set(S)
            if not bip(m, E, Ss) and not bip(m, E, V - Ss): return False
    return True
count = 0; survivors = []
def rec(i, classes):
    global count
    if i == n:
        count += 1
        m, E = image(classes)
        if len(E) > 2 * m - 2: return          # quick global check
        if sparse22_ok(m, E) and chi_le4(m, E) and odd_meet(m, E):
            survivors.append([[U[v] for v in c] for c in classes])
        return
    for c in classes:
        if all(not A[i][j] for j in c) and len(c) < 3:
            c.append(i); rec(i + 1, classes); c.pop()
    classes.append([i]); rec(i + 1, classes); classes.pop()
rec(0, [])
print(json.dumps({'partitions_checked': count, 'survivors': len(survivors), 'examples': survivors[:5]}))
