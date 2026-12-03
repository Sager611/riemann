#!/usr/bin/env python3
"""Moric-Pach / Kupavskii-Polyanskii screen (arXiv:1402.3694, confirmed Moric-Pach conjecture): in a diameter graph of a set of
DISTINCT points in R^d, any two d-cliques (unit regular (d-1)-simplices with union of diameter 1) share >= d - 2 vertices.
So an injective realisation of H as a diameter subgraph of R^d needs every two K_d of H to share >= d - 2 vertices.
(Exact combinatorial test; it says nothing about realisations with coincident points — use Theorem C's lift for those.)
Usage: kp_screen.py GRAPH.jsonl d   (jsonl lines with 'edges' (+ 'nv') or 'N','S')"""
import sys, json, itertools
fn, d = sys.argv[1], int(sys.argv[2])
for line in open(fn):
    rec = json.loads(line)
    if 'edges' in rec:
        N = rec.get('nv') or 1 + max(max(e) for e in rec['edges']); E = [tuple(e) for e in rec['edges']]
    else:
        N = rec['N']; SS = {s % N for s in rec['S']} | {(-s) % N for s in rec['S']}
        E = [(u, v) for u in range(N) for v in range(u + 1, N) if (v - u) % N in SS]
    adj = [set() for _ in range(N)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    cl = []
    def ext(R, P):
        if len(R) == d: cl.append(frozenset(R)); return
        for v in sorted(P):
            if not R or v > max(R): ext(R | {v}, P & adj[v])
    ext(frozenset(), set(range(N)))
    bad = None
    for A, B in itertools.combinations(cl, 2):
        if len(A & B) < d - 2: bad = (sorted(A), sorted(B), len(A & B)); break
    print(json.dumps({'graph': rec.get('name', fn), 'd': d, 'K_d count': len(cl), 'violation (injective excluded)': bad}))
