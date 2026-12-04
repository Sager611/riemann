"""petcol.py (agent geo5): all list colourings of the Petersen list instance z_jk -> [5] \ {j,k}, edges = disjoint pairs."""
import itertools
P = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(P[i]) & set(P[j])]
L = [[c for c in range(5) if c not in P[i]] for i in range(10)]
sols = []
def rec(i, col):
    if i == 10: sols.append(tuple(col)); return
    for c in L[i]:
        if all(not (col[j] == c and ((j, i) in E or (i, j) in E)) for j in range(i)):
            col.append(c); rec(i + 1, col); col.pop()
rec(0, [])
print('pairs', P); print('number of list colourings', len(sols))
# orbits under S5 acting simultaneously on indices and colours
def act(g, s):
    out = [None] * 10
    for i, (j, k) in enumerate(P):
        jj, kk = sorted((g[j], g[k])); out[P.index((jj, kk))] = g[s[i]]
    return tuple(out)
orb = set(); reps = []
for s in sols:
    if s in orb: continue
    reps.append(s)
    for g in itertools.permutations(range(5)): orb.add(act(g, s))
print('orbits under S5', len(reps))
for s in reps:
    classes = {c: [P[i] for i in range(10) if s[i] == c] for c in range(5)}
    print(classes)

