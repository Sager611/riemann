#!/usr/bin/env python3
"""Diagnostic: alpha/omega distribution of a Cayley family (atoms = orbits as in funnel.py). Usage: famstat.py GROUP CONJ"""
import sys, json, collections
sys.argv = [sys.argv[0], sys.argv[1], '0', '0', '/dev/null'] + sys.argv[2:]
import importlib.util
spec = importlib.util.spec_from_file_location('fn', __file__.replace('famstat.py', 'funnel.py')); fn = importlib.util.module_from_spec(spec); spec.loader.exec_module(fn)
gname = sys.argv[1]; els, mul = fn.group(gname); n = len(els)
e = next(i for i in range(n) if all(mul[i][j] == j for j in range(n)))
inv = [next(j for j in range(n) if mul[i][j] == e) for i in range(n)]
CONJ = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else []
def orbit(g):
    orb = {g}; fr = [g]
    while fr:
        x = fr.pop()
        for c in CONJ + [None]:
            ys = [inv[x]] if c is None else [mul[mul[c][x]][inv[c]], inv[x]]
            for z in ys:
                if z not in orb: orb.add(z); fr.append(z)
    return orb
atoms = []; seen = set()
for g in range(n):
    if g == e or g in seen: continue
    o = orbit(g); atoms.append(sorted(o)); seen |= o
full = (1 << n) - 1
def mis(cand, nonN):  # max independent set size within cand
    best = [0]
    def rec(c, s):
        if s + bin(c).count('1') <= best[0]: return
        if not c: best[0] = max(best[0], s); return
        v = (c & -c).bit_length() - 1
        rec(c & nonN[v], s + 1); rec(c & ~(1 << v), s)
    rec(cand, 0); return best[0]
stat = collections.Counter()
for mask in range(1, 1 << len(atoms)):
    S = [g for k, at in enumerate(atoms) if mask >> k & 1 for g in at]
    N = [0] * n
    for u in range(n):
        for s in S: N[u] |= 1 << mul[u][s]
    nonN = [full & ~N[u] & ~(1 << u) for u in range(n)]
    a = 1 + mis(nonN[e], nonN)
    w = 1 + mis(N[e], [N[u] for u in range(n)])  # clique = independent in complement: use N as 'compatible'
    stat[(len(S), a, w)] += 1
for k in sorted(stat): print(k, stat[k])
print('atoms', [len(a) for a in atoms])
