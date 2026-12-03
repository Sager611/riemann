#!/usr/bin/env python3
"""Graph constructors for agent crit8b (n = 8 candidates: K3-blow-ups of triangle-free graphs).
Usage as module: from graphs import *.  CLI: graphs.py NAME OUT.jsonl  (NAME in g13k3, clebschk3, g13, clebsch)"""
import sys, json, itertools

def circulant(N, S):
    SS = {s % N for s in S} | {(-s) % N for s in S}
    return N, sorted((u, v) for u in range(N) for v in range(u + 1, N) if (v - u) % N in SS)

def blowup(N, E, m):
    """G[K_m]: vertex (v, a) -> v*m + a; adjacent iff same v (a != b) or vw in E."""
    adj = {(min(a, b), max(a, b)) for a, b in E}
    out = []
    for v in range(N):
        for a in range(m):
            for b in range(a + 1, m):
                out.append((v * m + a, v * m + b))
    for (v, w) in sorted(adj):
        for a in range(m):
            for b in range(m):
                out.append(tuple(sorted((v * m + a, w * m + b))))
    return N * m, sorted(set(out))

def g13():
    return circulant(13, [1, 5])

def clebsch():
    # folded 5-cube: Z2^4, generators e1..e4 and 1111
    V = list(range(16)); gens = [1, 2, 4, 8, 15]
    return 16, sorted({(min(u, u ^ g), max(u, u ^ g)) for u in V for g in gens})

def adjsets(N, E):
    A = [set() for _ in range(N)]
    for a, b in E:
        A[a].add(b); A[b].add(a)
    return A

def alpha(N, E):
    A = adjsets(N, E); best = [0]
    def rec(cand, size):
        if size + len(cand) <= best[0]: return
        if not cand:
            best[0] = max(best[0], size); return
        v = min(cand)
        rec(cand - A[v] - {v}, size + 1)
        rec(cand - {v}, size)
    rec(set(range(N)), 0)
    return best[0]

def omega(N, E):
    A = adjsets(N, E); best = [0]
    def rec(cand, size):
        if size + len(cand) <= best[0]: return
        if not cand:
            best[0] = max(best[0], size); return
        v = min(cand)
        rec(cand & A[v], size + 1)
        rec(cand - {v}, size)
    rec(set(range(N)), 0)
    return best[0]

if __name__ == '__main__':
    name, out = sys.argv[1], sys.argv[2]
    if name == 'g13': N, E = g13()
    elif name == 'clebsch': N, E = clebsch()
    elif name == 'g13k3': N, E = blowup(*g13(), 3)
    elif name == 'clebschk3': N, E = blowup(*clebsch(), 3)
    else: raise SystemExit('unknown ' + name)
    rec = {'name': name, 'nv': N, 'edges': [list(e) for e in E]}
    with open(out, 'w') as f: f.write(json.dumps(rec) + '\n')
    print(json.dumps({'name': name, 'N': N, 'E': len(E), 'alpha': alpha(N, E), 'omega': omega(N, E)}))
