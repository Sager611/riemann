#!/usr/bin/env python3
"""crit5: peeling cores of existing exact five-contact sets (low5/exact) at several thresholds T.
Peeling removes, repeatedly, a vertex of far-degree <= 4 or a vertex u with N(u) <= N(v) for a non-adjacent v.
Far edges: d > T (exact rationals). Reports core size, min degree in the core, and a DSATUR colour count of the core.
Usage: cores.py file.json T1 [T2 ...]
"""
import json, sys, random
from fractions import Fraction as F

def load(path):
    D = json.load(open(path))
    C = [[F(t) for t in p] for p in D["contacts"]]
    if "SCALE" in D:
        Y = [[F(v, D["SCALE"]) for v in row] for row in D["points"]]
    else:
        Y = [[F(t) for t in p] for p in D["points"]]
    return F(D["R"]), C + Y

def core(n, N):
    alive = set(range(n))
    changed = True
    while changed:
        changed = False
        for u in sorted(alive):
            Nu = N[u] & alive
            if len(Nu) <= 4:
                alive.discard(u); changed = True; continue
            for v in alive:
                if v != u and v not in Nu and Nu <= N[v]:
                    alive.discard(u); changed = True; break
    return alive

def blocks(vs, adj):
    """biconnected components (as vertex sets with edge counts) of the graph on vs with adjacency adj (Tarjan)"""
    idx = {}; low = {}; st = []; out = []; c = [0]
    sys.setrecursionlimit(100000)
    def dfs(u, parent):
        idx[u] = low[u] = c[0]; c[0] += 1
        for w in adj[u]:
            if w == parent:
                continue
            if w not in idx:
                st.append((u, w)); dfs(w, u)
                low[u] = min(low[u], low[w])
                if low[w] >= idx[u]:
                    comp = []
                    while True:
                        e = st.pop(); comp.append(e)
                        if e == (u, w):
                            break
                    out.append(comp)
            elif idx[w] < idx[u]:
                st.append((u, w)); low[u] = min(low[u], idx[w])
    for u in vs:
        if u not in idx:
            dfs(u, None)
    return out

def is_gallai_tree(vs, adj):
    for comp in blocks(vs, adj):
        B = {x for e in comp for x in e}
        e = len(comp); b = len(B)
        if e == b * (b - 1) // 2:
            continue  # complete block
        if e == b and b % 2 == 1:
            continue  # odd cycle block
        return False
    return True

def core_gallai(n, N):
    """peeling with three reductions: degree <= 4; nested non-adjacent pair; a connected component of the
    degree-5 (low) vertices that is not a Gallai tree (degree-choosable, Erdos-Rubin-Taylor / Borodin)"""
    alive = core(n, N)
    while True:
        Nc = {u: N[u] & alive for u in alive}
        lowv = {u for u in alive if len(Nc[u]) == 5}
        adj = {u: Nc[u] & lowv for u in lowv}
        seen = set(); removed = False
        for s0 in lowv:
            if s0 in seen:
                continue
            comp = {s0}; stack = [s0]; seen.add(s0)
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y); comp.add(y); stack.append(y)
            if not is_gallai_tree(comp, {u: adj[u] & comp for u in comp}):
                alive -= comp; removed = True
                break
        if not removed:
            return alive
        Nn = [N[i] & alive if i in alive else frozenset() for i in range(n)]
        alive = core(n, [frozenset(x) for x in Nn]) & alive

def dsatur_count(verts, N):
    col = {}
    for _ in range(len(verts)):
        un = [u for u in verts if u not in col]
        u = max(un, key=lambda x: (len({col[w] for w in N[x] if w in col}), len(N[x] & verts)))
        used = {col[w] for w in N[u] if w in col}
        col[u] = min(c for c in range(len(verts) + 1) if c not in used)
    return len(set(col.values())) if col else 0

def main():
    R, P = load(sys.argv[1])
    n = len(P)
    D2 = [[sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) for j in range(n)] for i in range(n)]
    mx = max(D2[i][j] for i in range(n) for j in range(i + 1, n))
    for Ts in [a for a in sys.argv[2:] if not a.startswith("--")]:
        T = F(Ts); T2 = T * T
        N = [frozenset(j for j in range(n) if j != i and D2[i][j] > T2) for i in range(n)]
        A = core_gallai(n, N) if "--gallai" in sys.argv else core(n, N)
        Nc = {u: N[u] & A for u in A}
        md = min((len(Nc[u]) for u in A), default=0)
        k = dsatur_count(set(A), {u: Nc[u] for u in A}) if A else 0
        tri = 0
        if A:
            tri = sum(1 for u in A for v in Nc[u] if v > u for w in (Nc[u] & Nc[v]) if w > v)
        print(sys.argv[1].split('/')[-1], "R=%.6f" % float(R), "n=%d" % n, "maxd2=%.9f" % float(mx), "T=%s" % Ts,
              "edges=%d" % (sum(len(x) for x in N) // 2), "core=%d" % len(A), "core_min_deg=%d" % md,
              "core_dsatur_colours=%d" % k, "core_triangles=%d" % tri, flush=True)

if __name__ == "__main__":
    main()


