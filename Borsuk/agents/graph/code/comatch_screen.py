#!/usr/bin/env python3
"""Exact screen by Lemma Λ' (generalised link lemma, notes/F_comatching_links.md).
K ⊆ V(H) is CO-MATCHING if the non-adjacent pairs of H inside K are pairwise disjoint (max degree of H̄[K] <= 1).
In an injective realisation of H as a diameter subgraph in R^n, K is a join of singletons and pairs, hence affinely
independent and cospherical with circumradius R_K^2 < 1/2, so L = N_H(K) lies on a sphere S^(n-|K|) of radius
rho = sqrt(1 - R_K^2) > 1/sqrt2 in an (n-|K|+1)-flat.  With s = n - |K|:
  s = 0 : |L| <= 1                    s = 1 : H[L] has <= 1 edge
  s = 2 : H[L] pseudoforest           s = 3 : H[L] (2,2)-sparse, chi <= 4, no two vertex-disjoint odd cycles
  any s >= 1 : alpha(H[L]) <= 2  =>  chi(H[L]) <= s + 1
Cliques are co-matching, so this contains Lemma Λ.  Usage: comatch_screen.py IN.jsonl n OUT.jsonl [--maxL 20] [--first]"""
import sys, json, itertools
IN, n, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
MAXL = int(sys.argv[sys.argv.index('--maxL') + 1]) if '--maxL' in sys.argv else 20
FIRST = '--first' in sys.argv          # stop at the first violation per graph
def popcount(x): return bin(x).count('1')
def graph_from(rec):
    if 'S' in rec:
        N = rec['N']; S = set(rec['S']) | {N - s for s in rec['S']}
        adj = [sum(1 << ((i + s) % N) for s in S) for i in range(N)]; return N, adj
    nv = rec.get('nv') or 1 + max(max(e) for e in rec['edges'])
    adj = [0] * nv
    for a, b in rec['edges']: adj[a] |= 1 << b; adj[b] |= 1 << a
    return nv, adj
def cliques_of_size(N, adj, j):
    out = []
    def rec(Q, cand, start):
        if len(Q) == j: out.append(Q); return
        c = cand >> start
        v = start
        while c:
            if c & 1:
                rec(Q + [v], cand & adj[v], v + 1)
            c >>= 1; v += 1
    rec([], (1 << N) - 1, 0)
    return out
def sub_adj(adj, Lmask):
    verts = [v for v in range(len(adj)) if Lmask >> v & 1]; idx = {v: i for i, v in enumerate(verts)}
    a = [0] * len(verts)
    for v in verts:
        m = adj[v] & Lmask; w = 0
        while m:
            low = m & -m; u = low.bit_length() - 1; w |= 1 << idx[u]; m ^= low
        a[idx[v]] = w
    return a, verts
def n_edges(a, mask=None):
    if mask is None: mask = (1 << len(a)) - 1
    return sum(popcount(a[i] & mask) for i in range(len(a)) if mask >> i & 1) // 2
def components(a):
    seen = 0; comps = []
    for s in range(len(a)):
        if seen >> s & 1: continue
        comp = 1 << s; frontier = 1 << s
        while frontier:
            nxt = 0; f = frontier
            while f:
                low = f & -f; i = low.bit_length() - 1; nxt |= a[i]; f ^= low
            nxt &= ~comp; comp |= nxt; frontier = nxt
        seen |= comp; comps.append(comp)
    return comps
def bipartite(a, mask):
    col = {}
    for s in range(len(a)):
        if not (mask >> s & 1) or s in col: continue
        col[s] = 0; stack = [s]
        while stack:
            i = stack.pop(); m = a[i] & mask
            while m:
                low = m & -m; u = low.bit_length() - 1; m ^= low
                if u not in col: col[u] = 1 - col[i]; stack.append(u)
                elif col[u] == col[i]: return False
    return True
def colourable(a, k):
    m = len(a); order = sorted(range(m), key=lambda i: -popcount(a[i])); col = [-1] * m
    def bt(t):
        if t == m: return True
        i = order[t]; used = {col[u] for u in range(m) if a[i] >> u & 1 and col[u] >= 0}
        for c in range(k):
            if c not in used:
                col[i] = c
                if bt(t + 1): return True
        col[i] = -1; return False
    return bt(0)
def alpha_le2(a):
    m = len(a)
    for x, y, z in itertools.combinations(range(m), 3):
        if not (a[x] >> y & 1) and not (a[x] >> z & 1) and not (a[y] >> z & 1): return False
    return True
def sparse22_violation(a):
    """(2,2)-pebble game: returns a vertex mask Y with |E(Y)| > 2|Y| - 2, or None if every subset is (2,2)-sparse."""
    m = len(a); peb = [2] * m; out = [set() for _ in range(m)]          # directed pebble-covered edges u -> w
    def find_pebble(start, avoid):
        # DFS from start along directed edges to a vertex (not in avoid) with a free pebble; reverse path; return True
        prev = {start: None}; stack = [start]
        while stack:
            x = stack.pop()
            if x != start and x not in avoid and peb[x] > 0:
                peb[x] -= 1; y = x
                while prev[y] is not None:
                    p_ = prev[y]; out[p_].discard(y); out[y].add(p_); y = p_
                peb[start] += 1; return True
            for y in out[x]:
                if y not in prev: prev[y] = x; stack.append(y)
        return False
    def reach(u, v):
        seen = {u, v}; stack = [u, v]
        while stack:
            x = stack.pop()
            for y in out[x]:
                if y not in seen: seen.add(y); stack.append(y)
        return seen
    for u in range(m):
        for v in range(u + 1, m):
            if not (a[u] >> v & 1): continue
            while peb[u] + peb[v] < 3:
                if peb[u] < 2 and find_pebble(u, {v}): continue
                if peb[v] < 2 and find_pebble(v, {u}): continue
                if peb[u] + peb[v] < 3:
                    R = reach(u, v); return sum(1 << x for x in R)
            if peb[u] > 0: peb[u] -= 1; out[u].add(v)
            else: peb[v] -= 1; out[v].add(u)
    return None
def check_D(a):
    m = len(a)
    if m < 2: return None
    full = (1 << m) - 1
    Y = sparse22_violation(a)
    if Y is not None: return ('dense', Y)
    if not colourable(a, 4): return ('chi>=5', full)
    if m <= 16:
        for mask in range(1, full):
            if mask & 1 == 0: continue        # symmetry: S contains vertex 0
            if not bipartite(a, mask) and not bipartite(a, full ^ mask): return ('two_disjoint_odd_cycles', mask)
    return None

def check_link(adj, K, L, s):
    a, verts = sub_adj(adj, L)
    m = len(verts)
    if s == 0 and m >= 2: return ('A', verts[:2])
    if s == 1 and n_edges(a) >= 2: return ('B', n_edges(a))
    if s == 2:
        bad = [c for c in components(a) if n_edges(a, c) > popcount(c)]
        if bad: return ('C', [verts[i] for i in range(m) if bad[0] >> i & 1])
    if s == 3:
        r = check_D(a)
        if r: return ('D:' + r[0], [verts[i] for i in range(m) if r[1] >> i & 1])
    if s >= 1 and 3 <= m <= MAXL and alpha_le2(a) and not colourable(a, s + 1): return ('E', m)
    return None
def screen(N, adj):
    full = (1 << N) - 1
    viols = []; counts = {}
    # DFS over co-matching sets K (increasing vertex order); state: CN mask, set of vertices of K already having a non-neighbour in K
    def dfs(K, cn, used, start):
        j = len(K)
        if j >= 1:
            s = n - j
            counts[j] = counts.get(j, 0) + 1
            r = check_link(adj, K, cn, s)
            if r:
                viols.append({'K': K[:], 'type': r[0], 'cert': r[1]})
                if FIRST: return True
            if s == 0: return False
        for v in range(start, N):
            nonnb = [u for u in K if not (adj[v] >> u & 1)]
            if len(nonnb) > 1: continue
            if nonnb and nonnb[0] in used: continue
            cn2 = cn & adj[v] & ~(1 << v)
            if popcount(cn2) < 2: continue
            used2 = used | ({v, nonnb[0]} if nonnb else set())
            if dfs(K + [v], cn2 & ~(1 << v), used2, v + 1): return True
        return False
    dfs([], full, set(), 0)
    return viols, counts
fout = open(OUT, 'w'); tot = 0; killed = 0
for line in open(IN):
    rec = json.loads(line); N, adj = graph_from(rec); tot += 1
    viols, counts = screen(N, adj)
    out = {k: rec[k] for k in ('N', 'S', 'family', 'm', 'k', 'trial', 'nv', 'ne', 'name') if k in rec}
    out['n'] = n; out['n_violations'] = len(viols); out['first'] = viols[:3]; out['sets_checked'] = counts
    out['clique_only_violation'] = any(all(adj[a] >> b & 1 for a, b in itertools.combinations(v['K'], 2)) for v in viols)
    killed += bool(viols)
    fout.write(json.dumps(out) + '\n'); fout.flush()
print(json.dumps({'in': IN, 'n': n, 'graphs': tot, 'excluded_exactly': killed}))
