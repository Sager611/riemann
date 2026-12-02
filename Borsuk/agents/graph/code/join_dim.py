#!/usr/bin/env python3
"""Join-dimension obstruction (exact, elementary): if a graph H contains a complete multipartite subgraph K_{s_1,...,s_k}
(parts pairwise completely joined), then in any realisation as a diameter subgraph in R^n the difference spaces U_i of the
parts are pairwise orthogonal ((a−a')·(b−b') = 0 for every 4-cycle a b a' b'), and every part with s_i >= 3 lies on a sphere
inside its affine span, so dim U_i >= 2 (s_i >= 3), >= 1 (s_i = 2), >= 0 (s_i = 1).  Hence sum_i delta(s_i) <= n.
This script searches H for complete multipartite subgraphs with sum delta > n (parts of size 2 or 3 suffice).
Usage: join_dim.py critsub.jsonl n"""
import sys, json, itertools
n = int(sys.argv[2])
def search(adj, N, need):
    # find pairwise completely joined parts P_1..P_k (sizes 3 or 2), disjoint, with sum delta > n
    # candidate parts: independent-or-not triples/pairs; complete join between parts: every cross pair adjacent
    triples = [T for T in itertools.combinations(range(N), 3)]
    pairs = [P for P in itertools.combinations(range(N), 2)]
    def joined(P, Q):
        return all(q in adj[p] for p in P for q in Q)
    best = None
    # greedy/backtracking over parts, prefer triples (delta 2), then pairs (delta 1)
    parts_all = [(T, 2) for T in triples] + [(P, 1) for P in pairs]
    # index common neighbourhood for pruning
    def rec(chosen, cand, total):
        nonlocal best
        if total > n: best = chosen[:]; return True
        # upper bound: remaining candidates can add at most 2 * (#disjoint parts possible)
        for idx in range(len(cand)):
            P, dl = cand[idx]
            if total + dl + 2 * 0 <= total and False: continue
            newc = [(Q, dq) for (Q, dq) in cand[idx + 1:] if not (set(Q) & set(P)) and joined(P, Q)]
            chosen.append((P, dl))
            if rec(chosen, newc, total + dl): return True
            chosen.pop()
        return False
    rec([], parts_all, 0)
    return best
for line in open(sys.argv[1]):
    r = json.loads(line); N = len(r['verts']); E = [tuple(e) for e in r['edges']]
    adj = [set() for _ in range(N)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    b = search(adj, N, n)
    out = {'trial': r.get('trial'), 'nv': N, 'ne': len(E), 'n': n, 'obstruction': None}
    if b: out['obstruction'] = [[list(map(list, [r['verts'][v] for v in P])), dl] for P, dl in b]
    print(json.dumps(out), flush=True)
