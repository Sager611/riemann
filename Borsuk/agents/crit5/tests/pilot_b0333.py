import json, sys, time
from fractions import Fraction as F
sys.path.insert(0, ".")
from kpeel import locked
D = json.load(open("certs/b0333_610_full.json")); P = [[F(t) for t in p] for p in D["points"]]
S = json.load(open("certs/b0333_610_core099.json"))["indices"]
T2 = F(99, 100) ** 2
adj = {i: frozenset(j for j in S if j != i and sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2) for i in S}
V = frozenset(S)
for v in S[:3]:
    t0 = time.time(); res, m = locked(adj, v, V); print(v, "deg", len(adj[v]), "locked" if res else "Kempe-reducible", round(time.time() - t0, 1), "s", flush=True)
