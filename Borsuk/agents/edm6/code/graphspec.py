"""Graph specs for the SOS (level-2 Lasserre) pipeline: 'circ:N:s1,s2,..' (Cay(Z_N, ±S)), 'g6:<graph6>', 'json:PATH[:LINE]'
(record with nv, edges).  parse(spec) -> (nv, sorted edge list of pairs (a<b))."""
import json
def g6_decode(s):
    data = [ord(c) - 63 for c in s.strip()]
    n = data[0]; bits = []
    for x in data[1:]:
        for k in range(5, -1, -1): bits.append((x >> k) & 1)
    E = []; t = 0
    for j in range(1, n):
        for i in range(j):
            if bits[t]: E.append((i, j))
            t += 1
    return n, E
def parse(spec):
    kind, rest = spec.split(':', 1)
    if kind == 'circ':
        N, S = rest.split(':'); N = int(N); SS = {int(s) % N for s in S.split(',')}; SS |= {(-s) % N for s in SS}
        return N, sorted((a, b) for a in range(N) for b in range(a + 1, N) if (b - a) % N in SS)
    if kind == 'g6': return g6_decode(rest)
    if kind == 'json':
        parts = rest.split(':'); path = parts[0]; line = int(parts[1]) if len(parts) > 1 else 0
        rec = json.loads(open(path).read().splitlines()[line])
        return rec['nv'], sorted((min(a, b), max(a, b)) for a, b in rec['edges'])
    raise ValueError(spec)
