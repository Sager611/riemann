#!/usr/bin/env python3
"""Write the orthogonality graph of the 63-vector H4:01 core (R043) as an edge list for gf2.py FILE:."""
V = []
for line in open('Borsuk/certs/d1_orth/h4_01_core63.txt'):
    if line.startswith('#'): continue
    t = list(map(int, line.split())); V.append([(t[2 * i], t[2 * i + 1]) for i in range(4)])
def mul(x, y):
    a, b = x; c, d = y; return (a * c + b * d, a * d + b * c + b * d)
def ip(u, v):
    s = (0, 0)
    for x, y in zip(u, v): m = mul(x, y); s = (s[0] + m[0], s[1] + m[1])
    return s
n = len(V); E = [(i, j) for i in range(n) for j in range(i + 1, n) if ip(V[i], V[j]) == (0, 0)]
with open('Borsuk/agents/cex4/out/core63.edges', 'w') as f:
    for i, j in E: f.write('%d %d\n' % (i, j))
print(n, len(E))
