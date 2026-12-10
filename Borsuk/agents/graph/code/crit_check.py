import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, json, itertools
from pysat.solvers import Cadical153
def chi_ge(N, E, k):
    """True if graph is NOT (k-1)-colourable, i.e. chi >= k"""
    s = Cadical153(); var = lambda v, c: v * (k - 1) + c + 1
    for v in range(N): s.add_clause([var(v, c) for c in range(k - 1)])
    for a, b in E:
        for c in range(k - 1): s.add_clause([-var(a, c), -var(b, c)])
    if E: s.add_clause([var(E[0][0], 0)])
    r = not s.solve(); s.delete(); return r
def load(fn, T):
    rec = [json.loads(l) for l in open(fn)][T]
    if 'edges' in rec: E = [tuple(e) for e in rec['edges']]; N = rec.get('nv') or len(rec['verts'])
    else:
        N = rec['N']; S = set(rec['S']) | {N - s for s in rec['S']}
        E = [(i, j) for i in range(N) for j in range(i + 1, N) if (j - i) % N in S]
    return N, E
for fn, T, name in [((_paths_os.path.join(_paths_tmp(), 'g13e.jsonl')), 0, 'G13'), ((_paths_os.path.join(_paths_tmp(), 'gamma19.jsonl')), 0, 'Gamma19'), ('Borsuk/agents/graph/out/critsub_SG92.jsonl', 0, 'H0')]:
    N, E = load(fn, T)
    k = 7
    full = chi_ge(N, E, k)
    vcrit = all(not chi_ge(N - 1, [(a - (a > v), b - (b > v)) for a, b in E if v not in (a, b)], k) for v in range(N))
    ecrit_fail = [e for e in E if chi_ge(N, [f for f in E if f != e], k)]
    print(json.dumps({'graph': name, 'N': N, 'edges': len(E), 'chi>=7': full, 'vertex_critical': vcrit, 'edges_whose_removal_keeps_chi7': len(ecrit_fail), 'example': ecrit_fail[:3]}), flush=True)
