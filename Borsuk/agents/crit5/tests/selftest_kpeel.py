import json, sys
from fractions import Fraction as F
sys.path.insert(0, ".")
from kpeel import locked
D = json.load(open("certs/x_T95_M18.json")); P = [[F(t) for t in p] for p in D["points"]]; n = len(P)
T2 = F(19, 20) ** 2
adj = {i: frozenset(j for j in range(n) if j != i and sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2) for i in range(n)}
V = frozenset(range(n))
for v in (0, 36, 37, 5):
    print(v, locked(adj, v, V)[0])
C = frozenset(range(36))
print("circle-only v=5", locked(adj, 5, C)[0])
