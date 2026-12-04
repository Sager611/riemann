#!/usr/bin/env python3
"""edm6 kd_col_check.py — independent checker for the lemma clauses of kd_col_cegar.py (no pysat, no shared code).
For each logged clause: regenerate it from its justification, compare with the logged literals, and verify the justification:
  colouring  : a (d+1)-colouring c; clause = OR of edges inside colour classes (valid for every non-(d+1)-colourable graph);
  KP         : two d-sets sharing <= d-3 vertices; clause = NOT(all their edges) (Kupavskii–Polyanskii);
  Schur      : N+1 distinct d-sets; clause = NOT(all their edges) (Schur's conjecture, proved);
  Lambda'    : K, W (and two odd cycles for type D:two_disjoint_odd_cycles); with P = the edges asserted by the clause:
               K co-matching in P, W subset of the common P-neighbourhood of K, and P[W] violates Lambda'(s), s = d - |K|
               (A: |W|>=2; B: >= 2 edges; C: a connected part with more edges than vertices; D:dense: |E| > 2|W|-2;
               D:chi>=5: not 4-colourable; D:two_disjoint_odd_cycles: two vertex-disjoint odd cycles; E: alpha<=2 and not
               (s+1)-colourable).  All conditions are monotone in the edge set, so the clause holds for every valid graph.
  survivor   : full-assignment block (must be excluded separately; listed).
Then checks that the CNF's last len(LOG) clauses are exactly the logged clauses, with variable ids of e(a,b) recomputed
from kd_col_cegar.py's deterministic creation order (first appearance over 4-sets in lexicographic order).
Usage: kd_col_check.py d N LOG.jsonl FINAL.cnf"""
import sys, json, itertools
d, N, LOGF, CNF = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
eid = {}
for Q in itertools.combinations(range(N), 4):
    for a, b in itertools.combinations(Q, 2):
        if (a, b) not in eid: eid[(a, b)] = len(eid) + 1
assert len(eid) == N * (N - 1) // 2
def lit(sign, a, b):
    a, b = min(a, b), max(a, b); return eid[(a, b)] if sign else -eid[(a, b)]
def colourable(n, edges, k):
    adj = {v: set() for v in range(n)}
    for a, b in edges: adj[a].add(b); adj[b].add(a)
    order = sorted(range(n), key=lambda v: -len(adj[v])); col = {}
    def bt(i):
        if i == len(order): return True
        v = order[i]; used = {col[u] for u in adj[v] if u in col}
        for c in range(k):
            if c not in used:
                col[v] = c
                if bt(i + 1): return True
                del col[v]
        return False
    return bt(0)
def check_lambda(rec, P):
    K, W = rec['K'], rec['W']; s = d - len(K); typ = rec['type']
    Kpairs = [tuple(sorted(p)) for p in itertools.combinations(K, 2)]
    non = [p for p in Kpairs if p not in P]
    used = [v for p in non for v in p]
    if len(used) != len(set(used)): return 'K not co-matching'
    for u in W:
        if u in K: return 'W meets K'
        for q in K:
            if tuple(sorted((u, q))) not in P: return 'W not in N(K)'
    idx = {v: i for i, v in enumerate(W)}
    EW = [(idx[a], idx[b]) for a, b in itertools.combinations(W, 2) if tuple(sorted((a, b))) in P]
    m = len(W)
    if typ == 'A': return None if (s == 0 and m >= 2) else 'A fails'
    if typ == 'B': return None if (s == 1 and len(EW) >= 2) else 'B fails'
    if typ == 'C':
        if s != 2: return 'C wrong s'
        # some connected component of P[W] has more edges than vertices
        par = list(range(m))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for a, b in EW: par[f(a)] = f(b)
        comp = {}
        for v in range(m): comp.setdefault(f(v), [0, 0])[0] += 1
        for a, b in EW: comp[f(a)][1] += 1
        return None if any(ed > vs for vs, ed in comp.values()) else 'C fails'
    if typ == 'D:dense': return None if (s == 3 and len(EW) > 2 * m - 2) else 'dense fails'
    if typ == 'D:chi>=5': return None if (s == 3 and not colourable(m, EW, 4)) else 'chi fails'
    if typ == 'D:two_disjoint_odd_cycles':
        if s != 3: return 'odd wrong s'
        C1, C2 = rec['cycles']
        if set(C1) & set(C2) or len(C1) % 2 == 0 or len(C2) % 2 == 0 or len(set(C1)) != len(C1) or len(set(C2)) != len(C2): return 'cycles bad'
        for C in (C1, C2):
            for i in range(len(C)):
                if tuple(sorted((C[i], C[(i + 1) % len(C)]))) not in P: return 'cycle edge missing'
            for u in C:
                if u not in W: return 'cycle outside W'
        return None
    if typ == 'E':
        if s < 1: return 'E wrong s'
        adjw = set(EW) | {(b, a) for a, b in EW}
        for x, y, z in itertools.combinations(range(m), 3):
            if (x, y) not in adjw and (x, z) not in adjw and (y, z) not in adjw: return 'E alpha>2'
        return None if not colourable(m, EW, s + 1) else 'E colourable'
    return 'unknown type ' + typ
logged = []; bad = 0; counts = {}; survivors = []
for line in open(LOGF):
    rec = json.loads(line); typ = rec['type']; counts[typ] = counts.get(typ, 0) + 1
    cl = sorted(lit(sg, a, b) for sg, a, b in rec['clause_edges'])
    if typ == 'colouring':
        c = rec['col']; ok = len(c) == N and all(0 <= x <= d for x in c)
        regen = sorted(lit(1, a, b) for a, b in itertools.combinations(range(N), 2) if c[a] == c[b])
        ok = ok and regen == cl
    elif typ == 'KP':
        A, B = rec['A'], rec['B']
        ok = len(set(A)) == d and len(set(B)) == d and len(set(A) & set(B)) <= d - 3
        es = {tuple(sorted(p)) for p in itertools.combinations(A, 2)} | {tuple(sorted(p)) for p in itertools.combinations(B, 2)}
        ok = ok and sorted(lit(0, a, b) for a, b in es) == cl
    elif typ == 'Schur':
        Cs = [tuple(sorted(Q)) for Q in rec['cliques']]
        ok = len(set(Cs)) == N + 1 and all(len(set(Q)) == d for Q in Cs)
        es = {p for Q in Cs for p in itertools.combinations(Q, 2)}
        ok = ok and sorted(lit(0, a, b) for a, b in es) == cl
    elif typ == 'survivor':
        Es = {tuple(e_) for e_ in rec['edges']}
        ok = sorted((lit(0, a, b) if (a, b) in Es else lit(1, a, b)) for a, b in itertools.combinations(range(N), 2)) == cl
        survivors.append(sorted(Es))
    else:
        if any(sg for sg, a, b in rec['clause_edges']): ok = False
        else:
            P = {tuple(sorted((a, b))) for sg, a, b in rec['clause_edges']}
            why = check_lambda(rec, P); ok = why is None
            if not ok: print('FAIL', typ, why, rec.get('K'), rec.get('W'))
    if not ok: bad += 1
    logged.append(cl)
# CNF tail check
with open(CNF) as fi:
    hdr = fi.readline().split(); nv, nc = int(hdr[2]), int(hdr[3])
    cls = [sorted(int(x) for x in ln.split()[:-1]) for ln in fi if ln.strip() and not ln.startswith('c')]
assert len(cls) == nc
tail = cls[len(cls) - len(logged):]
tail_ok = tail == logged
print(json.dumps({'d': d, 'N': N, 'logged': len(logged), 'counts': counts, 'bad_justifications': bad, 'cnf_clauses': nc,
                  'base_clauses': nc - len(logged), 'cnf_tail_matches_log': tail_ok, 'survivors': len(survivors),
                  'VERDICT': 'OK' if bad == 0 and tail_ok else 'FAIL'}))
