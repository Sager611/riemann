import sys, json
sys.path.insert(0, 'code')
from graphs import g13, blowup
N, E = blowup(*g13(), 3)
S = sorted({s for s in range(1, 39) if s % 13 in (1, 5, 8, 12)} | {13, 26})
E2 = sorted((u, v) for u in range(39) for v in range(u + 1, 39) if (v - u) % 39 in S)
# isomorphism: circulant vertex x -> (x mod 13, x mod 3) -> blow-up vertex (x mod 13)*3 + (x mod 3)
phi = {x: (x % 13) * 3 + (x % 3) for x in range(39)}
img = sorted(tuple(sorted((phi[a], phi[b]))) for a, b in E2)
print(json.dumps({'S': S, 'S_half': [s for s in S if s <= 19], 'iso': img == sorted(E), 'deg': len(S)}))
