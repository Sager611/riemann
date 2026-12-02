#!/usr/bin/env python3
"""Independent certificate finder/verifier for Lemma Λ' (no code shared with comatch_screen.py).
For each graph: brute-force co-matching sets K (|K| = j, non-adjacent pairs inside K pairwise disjoint), L = common
neighbourhood, s = n - j; finds the first violation in order j = 2, 1, 3, 4, ... (pairs first) and prints an explicit
certificate: A (two points of L), B (two edges in L), C (a connected subgraph of H[L] with more edges than vertices,
as an edge list), D1 (two vertex-disjoint odd cycles, as cyclic vertex lists), D2 (Y with |E(Y)| >= 2|Y| - 1).
Each certificate is re-checked from the raw edge list before printing.
Usage: cert_verify.py IN.jsonl n OUT.jsonl [--labels]"""
import sys, json, itertools
from collections import deque
IN, n, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
def load(rec):
    if 'S' in rec:
        N = rec['N']; S = set(rec['S']) | {N - s for s in rec['S']}
        E = {(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in S}
        lab = list(range(N))
    else:
        E = {(min(a, b), max(a, b)) for a, b in rec['edges']}; N = rec.get('nv') or len(rec['verts'])
        lab = [tuple(v) for v in rec['verts']] if 'verts' in rec else list(range(N))
    return N, E, lab
def odd_cycle(Lset, adj):
    """explicit odd cycle in the graph induced on Lset, or None"""
    col = {}; par = {}
    for s0 in Lset:
        if s0 in col: continue
        col[s0] = 0; par[s0] = None; q = deque([s0])
        while q:
            x = q.popleft()
            for y in adj[x] & Lset:
                if y not in col: col[y] = 1 - col[x]; par[y] = x; q.append(y)
                elif col[y] == col[x]:
                    px = [x]; py = [y]
                    while par[px[-1]] is not None: px.append(par[px[-1]])
                    while par[py[-1]] is not None: py.append(par[py[-1]])
                    sx = set(px)
                    lca = next(v for v in py if v in sx)
                    cyc = px[:px.index(lca) + 1] + list(reversed(py[:py.index(lca)]))
                    return cyc
    return None
def is_cycle(c, E):
    return len(set(c)) == len(c) >= 3 and all((min(c[i], c[(i + 1) % len(c)]), max(c[i], c[(i + 1) % len(c)])) in E for i in range(len(c)))
def find(N, E, adj):
    order = [2, 1] + list(range(3, n + 1))
    for j in order:
        s = n - j
        for K in itertools.combinations(range(N), j):
            nonadj = [(a, b) for a, b in itertools.combinations(K, 2) if (a, b) not in E]
            if len({v for p in nonadj for v in p}) != 2 * len(nonadj): continue
            L = set(range(N)) - set(K)
            for k in K: L &= adj[k]
            if len(L) < 2: continue
            EL = [(a, b) for a, b in itertools.combinations(sorted(L), 2) if (a, b) in E]
            if s == 0: return {'K': K, 'type': 'A', 'L': sorted(L)[:2]}
            if s == 1 and len(EL) >= 2: return {'K': K, 'type': 'B', 'edges': EL[:2]}
            if s == 2:
                # connected component with |E| > |V|
                seen = set()
                for v in L:
                    if v in seen: continue
                    comp = {v}; q = [v]
                    while q:
                        x = q.pop()
                        for y in adj[x] & L:
                            if y not in comp: comp.add(y); q.append(y)
                    seen |= comp
                    ec = [(a, b) for a, b in EL if a in comp and b in comp]
                    if len(ec) > len(comp): return {'K': K, 'type': 'C', 'vertices': sorted(comp), 'edges': ec}
            if s == 3:
                Ls = sorted(L)
                if len(Ls) <= 18:
                    for r in range(2, len(Ls) + 1):
                        for Y in itertools.combinations(Ls, r):
                            Ys = set(Y); e = sum(1 for a, b in EL if a in Ys and b in Ys)
                            if e >= 2 * r - 1: return {'K': K, 'type': 'D2', 'Y': list(Y), 'edges_in_Y': e}
                        if r >= 10: break
                    # two disjoint odd cycles: try all odd cycles C1 (via subsets of size 3,5,7) and test L \ C1
                    for r in (3, 5, 7):
                        for Y in itertools.combinations(Ls, r):
                            c1 = odd_cycle(set(Y), adj)
                            if c1 is None or len(c1) != r: continue
                            c2 = odd_cycle(L - set(c1), adj)
                            if c2: return {'K': K, 'type': 'D1', 'cycles': [c1, c2]}
    return None
fout = open(OUT, 'w'); ok = 0; tot = 0
for line in open(IN):
    rec = json.loads(line); N, E, lab = load(rec); tot += 1
    adj = [set() for _ in range(N)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    c = find(N, E, adj)
    out = {k: rec[k] for k in ('N', 'S', 'trial', 'name') if k in rec}; out['n'] = n; out['cert'] = None; out['verified'] = False
    if c:
        K = c['K']; L = set(range(N)) - set(K)
        for k in K: L &= adj[k]
        nonadj = [(a, b) for a, b in itertools.combinations(K, 2) if (a, b) not in E]
        good = len({v for p in nonadj for v in p}) == 2 * len(nonadj)
        t = c['type']
        if t == 'A': good &= len(set(c['L']) & L) == 2 and len(K) == n
        if t == 'B': good &= all(a in L and b in L and (a, b) in E for a, b in c['edges']) and len(set(c['edges'])) == 2 and len(K) == n - 1
        if t == 'C': good &= set(c['vertices']) <= L and all((a, b) in E for a, b in c['edges']) and len(set(c['edges'])) > len(c['vertices']) and len(K) == n - 2
        if t == 'D2': good &= set(c['Y']) <= L and sum(1 for a, b in itertools.combinations(sorted(c['Y']), 2) if (a, b) in E) >= 2 * len(c['Y']) - 1 and len(K) == n - 3
        if t == 'D1':
            c1, c2 = c['cycles']
            good &= is_cycle(c1, E) and is_cycle(c2, E) and len(c1) % 2 == 1 and len(c2) % 2 == 1 and not set(c1) & set(c2) and set(c1) | set(c2) <= L and len(K) == n - 3
        out['verified'] = bool(good); ok += bool(good)
        lb = lambda v: lab[v]
        out['cert'] = {'type': t, 'K': [lb(v) for v in K], 'K_nonadjacent_pairs': [[lb(a), lb(b)] for a, b in nonadj], 'L_size': len(L)}
        for key in ('L', 'Y'):
            if key in c: out['cert'][key] = [lb(v) for v in c[key]]
        if 'edges' in c: out['cert']['edges'] = [[lb(a), lb(b)] for a, b in c['edges']]
        if 'cycles' in c: out['cert']['cycles'] = [[lb(v) for v in cy] for cy in c['cycles']]
        if 'vertices' in c: out['cert']['vertices'] = [lb(v) for v in c['vertices']]
        if 'edges_in_Y' in c: out['cert']['edges_in_Y'] = c['edges_in_Y']
    fout.write(json.dumps(out) + '\n'); fout.flush()
print(json.dumps({'in': IN, 'n': n, 'graphs': tot, 'verified_certificates': ok}))
