#!/usr/bin/env python3
"""CEGAR: is there a subgraph H of a base graph B with chi(H) >= C that passes Lemma Λ′ in R^n (notes/F_comatching_links.md)?
SAT variables x_e (e in E(B)).  Lazily added clauses: (i) for each found Λ′ violation of a proposed H, a witness edge set W
(all edges of W present => the same violation): OR_{e in W} not x_e; (ii) for each (C-1)-colouring c found for a proposed H:
OR_{e in E(B) monochromatic under c} x_e.  Clauses are also added for images under a given automorphism list.
UNSAT => every subgraph of B with chi >= C violates Λ′ in R^n (exact, given Λ′).  A proposed H with no violation and
chi >= C => survivor (printed).
Usage: cegar_lp.py BASE n C AUT OUT [MAXIT]   BASE in {SG92, KG92}; AUT in {none, dihedral, sym<k>}"""
import sys, json, itertools, random, time
from pysat.solvers import Cadical153
BASE, n, C, AUT, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
MAXIT = int(sys.argv[6]) if len(sys.argv) > 6 else 100000
random.seed(1)
m = 9
if BASE == 'SG92':
    V = [S for S in itertools.combinations(range(m), 2) if (S[1] - S[0]) % m not in (1, m - 1)]
else:
    V = list(itertools.combinations(range(m), 2))
idx = {v: i for i, v in enumerate(V)}; NV = len(V)
EB = [(i, j) for i in range(NV) for j in range(i + 1, NV) if not set(V[i]) & set(V[j])]
eid = {e: k + 1 for k, e in enumerate(EB)}
def ekey(a, b): return eid[(a, b) if a < b else (b, a)]
# automorphisms (as vertex permutations)
auts = []
if AUT == 'dihedral' or AUT.startswith('sym'):
    for r in range(m):
        for sgn in (1, -1):
            perm = lambda x, r=r, sgn=sgn: (sgn * x + r) % m
            auts.append([idx[tuple(sorted((perm(a), perm(b))))] for a, b in V])
if AUT.startswith('sym') and BASE == 'KG92':
    k = int(AUT[3:])
    for _ in range(k):
        p = list(range(m)); random.shuffle(p)
        auts.append([idx[tuple(sorted((p[a], p[b])))] for a, b in V])
if not auts: auts = [list(range(NV))]
solver = Cadical153(); nclauses = 0
for k in range(1, len(EB) + 1): solver.add_clause([k, -k])
try:
    solver.set_phases([k for k in range(1, len(EB) + 1)])
except Exception:
    pass
def add(cl):
    global nclauses
    seen = set()
    for pm in auts:
        c2 = tuple(sorted(s * ekey(pm[a], pm[b]) for s, (a, b) in cl))
        if c2 not in seen:
            seen.add(c2); solver.add_clause(list(c2)); nclauses += 1
# ---------- Λ′ violation finder (pairs first), returns witness edge lists ----------
def violations(Hadj, Eset, limit):
    out = []
    order = [2, 1] + list(range(3, n + 1))
    for j in order:
        s = n - j
        if s < 0: continue
        for K in itertools.combinations(range(NV), j):
            nonadj = [(a, b) for a, b in itertools.combinations(K, 2) if (a, b) not in Eset]
            if len({v for p in nonadj for v in p}) != 2 * len(nonadj): continue
            L = set(range(NV)) - set(K)
            for k_ in K: L &= Hadj[k_]
            if len(L) < 2: continue
            Kedges = [(a, b) for a, b in itertools.combinations(K, 2) if (a, b) in Eset]
            # minimal co-matching witness inside K: all present edges (simple; valid)
            def wit(Z, inner):
                return [(1, (k_, z)) for k_ in K for z in Z] + [(1, e) for e in inner] + [(1, e) for e in Kedges]
            EL = [(a, b) for a, b in itertools.combinations(sorted(L), 2) if (a, b) in Eset]
            if s == 0:
                Z = sorted(L)[:2]; out.append(wit(Z, []))
            elif s == 1 and len(EL) >= 2:
                e1, e2 = EL[0], EL[1]; out.append(wit(sorted(set(e1) | set(e2)), [e1, e2]))
            elif s == 2:
                seen = set()
                for v in L:
                    if v in seen: continue
                    comp = {v}; q = [v]
                    while q:
                        x = q.pop()
                        for y in Hadj[x] & L:
                            if y not in comp: comp.add(y); q.append(y)
                    seen |= comp
                    ec = [(a, b) for a, b in EL if a in comp and b in comp]
                    if len(ec) > len(comp): out.append(wit(sorted(comp), ec)); break
            elif s == 3:
                Ls = sorted(L); found = False
                li = {v: i for i, v in enumerate(Ls)}
                a_ = [0] * len(Ls)
                for x, y in EL: a_[li[x]] |= 1 << li[y]; a_[li[y]] |= 1 << li[x]
                Ym = sparse22_violation(a_)
                if Ym is not None:
                    Y = [Ls[i] for i in range(len(Ls)) if Ym >> i & 1]; Ys = set(Y)
                    ey = [(a, b) for a, b in EL if a in Ys and b in Ys]
                    out.append(wit(Y, ey[:2 * len(Y) - 1])); found = True
                if not found:
                    for r1 in (3, 5, 7):
                        for Y in itertools.combinations(Ls, r1):
                            c1 = odd_cyc(set(Y), Hadj)
                            if c1 is None or len(c1) != r1: continue
                            c2 = odd_cyc(L - set(c1), Hadj)
                            if c2:
                                ce = [tuple(sorted((c[i], c[(i + 1) % len(c)]))) for c in (c1, c2) for i in range(len(c))]
                                out.append(wit(c1 + c2, ce)); found = True; break
                        if found: break
            if len(out) >= limit: return out
    return out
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

from collections import deque
def odd_cyc(Lset, Hadj):
    col = {}; par = {}
    for s0 in Lset:
        if s0 in col: continue
        col[s0] = 0; par[s0] = None; q = deque([s0])
        while q:
            x = q.popleft()
            for y in Hadj[x] & Lset:
                if y not in col: col[y] = 1 - col[x]; par[y] = x; q.append(y)
                elif col[y] == col[x]:
                    px = [x]; py = [y]
                    while par[px[-1]] is not None: px.append(par[px[-1]])
                    while par[py[-1]] is not None: py.append(par[py[-1]])
                    sx = set(px); lca = next(v for v in py if v in sx)
                    return px[:px.index(lca) + 1] + list(reversed(py[:py.index(lca)]))
    return None
def colour(Eset, k):
    s = Cadical153(); var = lambda v, c: v * k + c + 1
    for v in range(NV):
        s.add_clause([var(v, c) for c in range(k)])
    for a, b in Eset:
        for c in range(k): s.add_clause([-var(a, c), -var(b, c)])
    s.add_clause([var(0, 0)])
    if s.solve():
        mdl = set(x for x in s.get_model() if x > 0)
        return [next(c for c in range(k) if var(v, c) in mdl) for v in range(NV)]
    return None
t0 = time.time(); it = 0; fo = open(OUT, 'w')
while it < MAXIT:
    it += 1
    if not solver.solve():
        msg = {'result': 'UNSAT', 'base': BASE, 'n': n, 'C': C, 'iterations': it, 'clauses': nclauses, 'sec': round(time.time() - t0, 1)}
        print(json.dumps(msg)); fo.write(json.dumps(msg) + '\n'); break
    mdl = set(x for x in solver.get_model() if x > 0)
    Eset = {EB[k] for k in range(len(EB)) if (k + 1) in mdl}
    Hadj = [set() for _ in range(NV)]
    for a, b in Eset: Hadj[a].add(b); Hadj[b].add(a)
    vs = violations(Hadj, Eset, 25)
    if it % 10 == 0:
        print(json.dumps({'it': it, 'clauses': nclauses, 'edges': len(Eset), 'viol': len(vs), 'sec': round(time.time() - t0, 1)}), flush=True)
    if vs:
        for w in vs: add([(-1, e) for _, e in w])
        continue
    c = colour(Eset, C - 1)
    if c is None:
        msg = {'result': 'SURVIVOR', 'base': BASE, 'n': n, 'C': C, 'iterations': it, 'edges': sorted(Eset), 'verts': V}
        print(json.dumps({k: msg[k] for k in ('result', 'iterations')})); fo.write(json.dumps(msg) + '\n'); break
    mono = [(1, e) for e in EB if c[e[0]] == c[e[1]]]
    add(mono)
