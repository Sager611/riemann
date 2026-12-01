#!/usr/bin/env python3
"""Graph families for graph-first screening (cex4).  build(spec) -> (N, E).
Specs: any qstar/gf2 spec; MYC(spec) Mycielskian; GMYC(spec,r) generalised Mycielskian with r levels;
HAJ(spec1,spec2) Hajos join on the first edges; JOIN(spec1,spec2); CAY(n;s1,s2,...) circulant; KN(m,k), SG(m,k)."""
import sys, itertools, re
sys.path.insert(0, 'Borsuk/agents/cex4')
from qstar import load as load0
def split_args(s):
    out, depth, cur = [], 0, ''
    for ch in s:
        if ch == ',' and depth == 0: out.append(cur); cur = ''; continue
        if ch == '(': depth += 1
        if ch == ')': depth -= 1
        cur += ch
    out.append(cur); return out
def myc(N, E):
    E2 = list(E) + [(u, N + v) for u, v in E] + [(v, N + u) for u, v in E] + [(N + u, 2 * N) for u in range(N)]
    return 2 * N + 1, E2
def gmyc(N, E, r):
    # levels 0..r-1 copies; level 0 = G; level i+1 vertex u' adjacent to level-i neighbours of u; apex adjacent to level r-1
    Es = []
    Es += list(E)
    for i in range(1, r):
        for u, v in E:
            Es.append(((i - 1) * N + u, i * N + v)); Es.append(((i - 1) * N + v, i * N + u))
    apex = r * N
    Es += [((r - 1) * N + u, apex) for u in range(N)]
    return r * N + 1, [tuple(sorted(e)) for e in Es]
def hajos(N1, E1, N2, E2):
    (a, b) = E1[0]; (c, d) = E2[0]
    # identify a with c (vertex a of G1 = vertex c of G2), delete ab and cd, add b-d
    m = {}; nxt = N1
    for v in range(N2):
        if v == c: m[v] = a
        else: m[v] = nxt; nxt += 1
    E = [e for e in E1 if e != (a, b)] + [tuple(sorted((m[u], m[v]))) for (u, v) in E2 if (u, v) != (c, d)] + [tuple(sorted((b, m[d])))]
    return nxt, E
def join(N1, E1, N2, E2):
    return N1 + N2, list(E1) + [(N1 + u, N1 + v) for u, v in E2] + [(u, N1 + v) for u in range(N1) for v in range(N2)]
def circ(n, S):
    E = set()
    for i in range(n):
        for s in S: E.add(tuple(sorted((i, (i + s) % n))))
    return n, sorted(E)
def kneser(m, k, stable):
    V = [S for S in itertools.combinations(range(m), k) if not stable or all((b - a) % m not in (1, m - 1) for a, b in itertools.combinations(S, 2))]
    return len(V), [(i, j) for i in range(len(V)) for j in range(i + 1, len(V)) if not set(V[i]) & set(V[j])]
def build(spec):
    spec = spec.strip()
    mm = re.match(r'^(MYC|GMYC|HAJ|JOIN|CAY|KN|SG)\((.*)\)$', spec)
    if not mm: return load0(spec)
    f, args = mm.group(1), split_args(mm.group(2))
    if f == 'MYC': return myc(*build(args[0]))
    if f == 'GMYC': return gmyc(*build(args[0]), int(args[1]))
    if f == 'HAJ': N1, E1 = build(args[0]); N2, E2 = build(args[1]); return hajos(N1, [tuple(sorted(e)) for e in E1], N2, [tuple(sorted(e)) for e in E2])
    if f == 'JOIN': return join(*build(args[0]), *build(args[1]))
    if f == 'CAY': n = int(args[0]); return circ(n, [int(x) for x in args[1:]])
    if f in ('KN', 'SG'): return kneser(int(args[0]), int(args[1]), f == 'SG')
if __name__ == '__main__':
    N, E = build(sys.argv[1]); print(N, len(E))
