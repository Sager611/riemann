import json, itertools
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
n = len(V); orth = lambda i, j: ip(V[i], V[j]) == (0, 0)
L = [j for j in range(n) if j != 1 and orth(1, j)]
print('N(1) size', len(L), L)
S = [0, 30, 32, 33]; T = [x for x in L if x not in S]
def odd_cycle(vs):
    # shortest odd cycle via BFS 2-colouring conflict
    for s in vs:
        col = {s: 0}; par = {s: None}; q = [s]
        while q:
            x = q.pop(0)
            for y in vs:
                if y != x and orth(x, y):
                    if y not in col: col[y] = 1 - col[x]; par[y] = x; q.append(y)
                    elif col[y] == col[x]:
                        # build cycle x..s..y
                        px = [x]; 
                        while par[px[-1]] is not None: px.append(par[px[-1]])
                        py = [y]
                        while par[py[-1]] is not None: py.append(par[py[-1]])
                        while len(px) > 1 and len(py) > 1 and px[-2] == py[-2]: px.pop(); py.pop()
                        cyc = px + py[::-1][1:]
                        return cyc
    return None
c1 = odd_cycle(S); c2 = odd_cycle(T)
print('odd cycle in S:', c1, 'odd cycle in N(1)-S:', c2)
for c in (c1, c2):
    assert len(c) % 2 == 1 and all(orth(c[i], c[(i + 1) % len(c)]) for i in range(len(c)))
    assert all(orth(1, x) for x in c)
assert not set(c1) & set(c2)
print('VERIFIED exactly in Z[phi]: two vertex-disjoint odd cycles in the neighbourhood of vertex 1')
