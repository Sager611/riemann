import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import json, random
from pysat.solvers import Cadical153
def colourable(N, E, k):
    s = Cadical153(); var = lambda v, c: v * k + c + 1
    for v in range(N): s.add_clause([var(v, c) for c in range(k)])
    for a, b in E:
        for c in range(k): s.add_clause([-var(a, c), -var(b, c)])
    if E: s.add_clause([var(E[0][0], 0)])
    r = s.solve(); s.delete(); return r
N = 19; S = {1, 2, 3, 5, 7}; S |= {N - s for s in S}
E = [(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in S]
# deterministic greedy: try removing edges in order of difference 1 first, then others
order = sorted(E, key=lambda e: (min((e[1] - e[0]) % N, (e[0] - e[1]) % N), e))
cur = list(E)
for e in order:
    trial = [f for f in cur if f != e]
    if not colourable(N, trial, 6): cur = trial
crit = all(colourable(N, [f for f in cur if f != e], 6) for e in cur)
print(json.dumps({'edges': len(cur), 'removed': sorted(set(E) - set(cur)), 'edge_critical': crit, 'chi7': not colourable(N, cur, 6)}))
open((_paths_os.path.join(_paths_tmp(), 'gamma19star.jsonl')), 'w').write(json.dumps({'nv': N, 'edges': cur, 'name': 'Gamma19*'}) + '\n')
