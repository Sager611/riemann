#!/usr/bin/env python3
"""Zig-zag test (Simonyi-Tardos 2006): if G is topologically t-chromatic (coind B0(G) >= t-1), every proper colouring with
linearly ordered colours has a complete bipartite K_{ceil(t/2), floor(t/2)} whose t vertices get distinct colours that
alternate between the two sides.  A proper colouring with no such zig-zag K_{4,3} (t = 7) certifies coind B0(G) <= 5.
SAT: variables x[v][c] (c < C colours); proper; for every K_{4,3} (A, B) in G and every zig-zag colour pattern forbid ... (encoded
by forbidding, for each K_{4,3} and each 7-subset of colours, the alternating assignment up to the order inside each side).
Usage: zigzag.py critsub.jsonl C"""
import sys, json, itertools
from pysat.solvers import Cadical153
C = int(sys.argv[2]); WEAK = '--weak' in sys.argv   # weak: forbid 'A within its colour set and B within its set' without the distinctness escape (stronger condition; SAT still certifies)
def k43s(n, adj):
    out = []
    for A in itertools.combinations(range(n), 4):
        common = set(range(n))
        for a in A: common &= adj[a]
        common -= set(A)
        if len(common) >= 3:
            for B in itertools.combinations(sorted(common), 3): out.append((A, B))
    return out
for line in open(sys.argv[1]):
    r = json.loads(line); n = len(r['verts']); E = [tuple(e) for e in r['edges']]
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    K = k43s(n, adj)
    var = lambda v, c: v * C + c + 1
    s = Cadical153(); top = n * C
    for v in range(n): s.add_clause([var(v, c) for c in range(C)])
    for v in range(n):
        for c1, c2 in itertools.combinations(range(C), 2): s.add_clause([-var(v, c1), -var(v, c2)])
    for a, b in E:
        for c in range(C): s.add_clause([-var(a, c), -var(b, c)])
    # zig-zag: sorted colours c1<...<c7 alternate sides: the 4-side gets c1,c3,c5,c7 and the 3-side gets c2,c4,c6
    for (A, B) in K:
        for cols in itertools.combinations(range(C), 7):
            sideA = [cols[0], cols[2], cols[4], cols[6]]; sideB = [cols[1], cols[3], cols[5]]
            # forbid: A's vertices take exactly the colours sideA (some bijection) and B's take sideB
            # encode with auxiliary literals: y = (all of A coloured within sideA) & (all of B within sideB) -> since proper colouring of
            # K_{4,3} forces distinct colours across sides and A's 4 vertices may repeat colours, require distinctness via 'cover'.
            clause = []
            for a in A: clause.extend(var(a, c) for c in range(C) if c not in sideA)
            for b in B: clause.extend(var(b, c) for c in range(C) if c not in sideB)
            # if every vertex of A uses a colour in sideA and every vertex of B a colour in sideB, the colours on A are
            # 4 values in a 4-set: they must all be distinct, else not colourful; add distinctness inside A as the remaining case
            for a1, a2 in itertools.combinations(A, 2):
                for c in sideA:
                    pass
            # we forbid only the fully colourful case: add the clause OR(some vertex outside its side set) OR (two A vertices equal)
            eq = []
            if WEAK: s.add_clause(clause); continue
            for a1, a2 in itertools.combinations(A, 2):
                for c in sideA:
                    top += 1; e = top; s.add_clause([-e, var(a1, c)]); s.add_clause([-e, var(a2, c)]); eq.append(e)
            for b1, b2 in itertools.combinations(B, 2):
                for c in sideB:
                    top += 1; e = top; s.add_clause([-e, var(b1, c)]); s.add_clause([-e, var(b2, c)]); eq.append(e)
            s.add_clause(clause + eq)
    ok = s.solve()
    rec = {'trial': r.get('trial'), 'nv': n, 'ne': len(E), 'K43': len(K), 'colours': C, 'zigzag_free_colouring': bool(ok)}
    if ok:
        model = set(l for l in s.get_model() if l > 0)
        col = [next(c for c in range(C) if var(v, c) in model) for v in range(n)]
        assert all(col[a] != col[b] for a, b in E), 'not proper'
        bad = 0
        for (A, B) in K:
            ca = [col[a] for a in A]; cb = [col[b] for b in B]
            if len(set(ca + cb)) == 7:
                srt = sorted(ca + cb); sideA = set(srt[0::2]); sideB = set(srt[1::2])
                if set(ca) == sideA and set(cb) == sideB: bad += 1
        rec['verified_no_zigzag_K43'] = (bad == 0); rec['colouring'] = col
    print(json.dumps(rec), flush=True)
    s.delete()
