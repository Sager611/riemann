#!/usr/bin/env python3
"""Exact local screening of candidate graphs by the link lemma (notes/D_link_lemma.md).
If H is a diameter subgraph in R^n and Q is a j-clique of H, its common neighbourhood L = N_H(Q) lies on a sphere S^(n-j)
of radius sqrt((j+1)/(2j)) > 1/sqrt2 in an (n-j+1)-flat with all distances <= 1 (and H[L] is a subgraph of its unit pairs).
Checks (each violation is an exact certificate of non-realisability in R^n):
  A  j = n   : |L| <= 1
  B  j = n-1 : H[L] has <= 1 edge
  C  j = n-2 : H[L] is a pseudoforest (every component |E| <= |V|)          [Kupavskii 2014 Lemma 3 + Hopf-Pannwitz]
  D  j = n-3 : every Y in L spans <= 2|Y|-2 edges; chi(H[L]) <= 4; no two vertex-disjoint odd cycles   [Kupavskii Thm 2]
  E  any j >= 1 (j >= 0 for the whole graph): if alpha(H[L]) <= 2 then chi(H[L]) <= n-j+1      [Theorem A']
Input: JSONL lines with 'N' and 'S' (circulant Cay(Z_N, +-S)) or 'edges' (+ optional 'nv'); --n DIM.
Usage: link_screen.py IN.jsonl n OUT.jsonl [--maxL 20]"""
import sys, json, itertools
IN, n, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
MAXL = int(sys.argv[sys.argv.index('--maxL') + 1]) if '--maxL' in sys.argv else 20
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
fout = open(OUT, 'w'); tot = 0; killed = 0
for line in open(IN):
    rec = json.loads(line); N, adj = graph_from(rec); tot += 1
    viol = None
    for j in (n, n - 1, n - 2, n - 3, 0):
        if j < 0 or viol: continue
        Qs = cliques_of_size(N, adj, j) if j > 0 else [[]]
        for Q in Qs:
            L = (1 << N) - 1
            for v in Q: L &= adj[v]
            for v in Q: L &= ~(1 << v)
            a, verts = sub_adj(adj, L)
            if j == n and len(verts) >= 2: viol = ('A', Q, verts[:2]); break
            if j == n - 1 and n_edges(a) >= 2: viol = ('B', Q, n_edges(a)); break
            if j == n - 2:
                bad = [c for c in components(a) if n_edges(a, c) > popcount(c)]
                if bad: viol = ('C', Q, [verts[i] for i in range(len(verts)) if bad[0] >> i & 1]); break
            if j == n - 3 and j >= 1:
                r = check_D(a)
                if r: viol = ('D:' + r[0], Q, [verts[i] for i in range(len(verts)) if r[1] >> i & 1]); break
            if len(verts) <= MAXL and len(verts) >= 3 and alpha_le2(a) and not colourable(a, n - j + 1):
                viol = ('E', Q, len(verts)); break
    out = {k: rec[k] for k in ('N', 'S', 'family', 'm', 'k', 'trial', 'nv', 'ne') if k in rec}
    out['n'] = n; out['violation'] = viol
    killed += viol is not None
    fout.write(json.dumps(out) + '\n')
print(json.dumps({'in': IN, 'n': n, 'graphs': tot, 'excluded_exactly': killed}))
