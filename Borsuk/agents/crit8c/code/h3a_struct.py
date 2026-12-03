#!/usr/bin/env python3
"""Structure of H3a around its maximum cliques (agent crit8c). Usage: h3a_struct.py GRAPH.jsonl"""
import sys, json, itertools, collections
rec = json.loads(open(sys.argv[1]).readline()); n = rec['nv']; E = [tuple(e) for e in rec['edges']]
adj = [set() for _ in range(n)]
for a, b in E: adj[a].add(b); adj[b].add(a)
cl = []
def bk(R, P, X):
    if not P and not X: cl.append(sorted(R)); return
    for v in list(P):
        bk(R | {v}, P & adj[v], X & adj[v]); P = P - {v}; X = X | {v}
bk(set(), set(range(n)), set())
sz = collections.Counter(len(c) for c in cl); print('maximal cliques by size', sorted(sz.items()))
K7 = [c for c in cl if len(c) == 7]; print('K7s:', K7)
cover = collections.Counter(v for c in K7 for v in c); print('vertices in K7s:', sorted(cover.items()))
for c in K7[:3]:
    print('--- K7', c)
    hist = collections.Counter()
    for u in range(n):
        if u in c: continue
        k = len(adj[u] & set(c)); hist[k] += 1
    print('  #K7-neighbours of outside vertices:', sorted(hist.items()))
    for u in range(n):
        if u in c: continue
        k = adj[u] & set(c)
        if len(k) >= 5: print('  u', u, 'adjacent to', sorted(k), 'missing', sorted(set(c) - k))
# pairwise intersections of K7s
for a, b in itertools.combinations(range(len(K7)), 2):
    print('K7', a, b, 'share', len(set(K7[a]) & set(K7[b])))
deg = [len(adj[v]) for v in range(n)]; print('degrees', deg)
