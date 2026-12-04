"""core.py (agent geo5): minimal inconsistent colour-constraint sets inside a failing float set.
Modes: COL (plain 5-colouring of G_T(K), all far pairs are constraints), SEP1 (contacts precoloured p_a -> a; constraints =
point-point far edges + point-contact far relations), SEP1C (contacts clustered at distance < 1/2, one anchored colour per cluster).
Group-MUS by deletion with selector literals (CaDiCaL): the result is constraint-minimal (dropping any one constraint makes it colourable).
Usage: core.py MODE T NAME|FILE.npy [OUT.json]"""
import sys, os, json
import numpy as np
from pysat.solvers import Cadical153
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 't4dep', 'o5'))


def load(name):
    if name.endswith('.npy'): return np.load(name)[:, :4]
    import blockers
    for B in blockers.load_all():
        if B['name'] == name: return B['Xf']
    raise SystemExit('unknown set ' + name)


def clusters(D, merge):
    cl = list(range(5)); ch = True
    while ch:
        ch = False
        for a in range(5):
            for b in range(5):
                if D[a, b] < merge and cl[a] != cl[b]: m = min(cl[a], cl[b]); cl[a] = cl[b] = m; ch = True
    ids = sorted(set(cl)); return [ids.index(c) for c in cl], len(ids)


def build(X, T, mode):
    n = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(2), 0)); far = D >= T; np.fill_diagonal(far, False)
    groups = []      # each group: (kind, data, clauses)
    v = lambda i, c: 5 * i + c + 1
    base = []
    if mode == 'COL':
        for i in range(n): base.append([v(i, c) for c in range(5)])
        for i in range(n):
            for j in range(i + 1, n):
                if far[i, j]: groups.append(('e', (i, j), [[-v(i, c), -v(j, c)] for c in range(5)]))
        # symmetry breaking is NOT used (keeps minimality exact)
    else:
        if mode == 'SEP1C': cl, ncl = clusters(D, 0.5)
        else: cl, ncl = list(range(5)), 5
        # contacts: colour = cluster index (anchored); free colours ncl..4
        for a in range(5): base.append([v(a, cl[a])])
        for i in range(5, n): base.append([v(i, c) for c in range(5)])
        for i in range(5, n):
            for a in range(5):
                if far[i, a]: groups.append(('f', (i, a), [[-v(i, cl[a])]]))
            for j in range(i + 1, n):
                if far[i, j]: groups.append(('e', (i, j), [[-v(i, c), -v(j, c)] for c in range(5)]))
        # contact-contact pairs: anchored colours distinct automatically (different clusters); same cluster must not be far
        for a in range(5):
            for b in range(a + 1, 5):
                if cl[a] == cl[b] and far[a, b]: raise SystemExit('cluster contains a far pair')
    return n, D, far, base, groups


def mus(n, base, groups):
    s = Cadical153(); sel0 = 5 * n + 1
    for c in base: s.add_clause(c)
    for k, (_, _, cls) in enumerate(groups):
        for c in cls: s.add_clause([-(sel0 + k)] + c)
    S = list(range(len(groups)))
    if s.solve(assumptions=[sel0 + k for k in S]): return None
    for _ in range(6):
        s.solve(assumptions=[sel0 + k for k in S]); core = set(s.get_core() or []); S2 = [k for k in S if sel0 + k in core]
        if len(S2) == len(S): break
        S = S2
    i = 0
    while i < len(S):
        trial = S[:i] + S[i + 1:]
        if not s.solve(assumptions=[sel0 + k for k in trial]): S = trial
        else: i += 1
    s.delete(); return S


if __name__ == '__main__':
    mode, T, name = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    X = load(name); n, D, far, base, groups = build(X, T, mode)
    S = mus(n, base, groups)
    if S is None: print(json.dumps({'set': name, 'mode': mode, 'T': T, 'colourable': True})); sys.exit(0)
    G = [groups[k] for k in S]
    E = [g[1] for g in G if g[0] == 'e']; Fr = [g[1] for g in G if g[0] == 'f']
    pts = sorted(set([a for e in E for a in e] + [f[0] for f in Fr]))
    P = [p for p in pts if p >= 5]; C = [p for p in pts if p < 5]
    deg = {p: sum(1 for e in E if p in e) for p in pts}
    farc = {p: sorted(a for (q, a) in Fr if q == p) for p in P}
    if mode == 'COL':
        info = [{'v': int(p), 'contact': p < 5, 'deg': deg[p], '|x|2': round(float((X[p] ** 2).sum()), 5)} for p in pts]
    else:
        info = [{'v': int(p), 'far_contacts': farc[p], 'list_size': 5 - len(farc[p]), 'deg_pts': deg[p], '|x|2': round(float((X[p] ** 2).sum()), 5)} for p in P]
    rec = {'set': name, 'mode': mode, 'T': T, 'n_set': n, 'n_constraints_total': len(groups), 'core_constraints': len(S),
           'core_points': len(P), 'core_contacts_in_edges': [int(c) for c in C], 'core_edges': len(E), 'core_far_contact_rel': len(Fr),
           'min_far_dist_in_core': round(float(min([D[a, b] for a, b in E] + [D[a, b] for a, b in Fr])), 6), 'vertices': info,
           'edges': [[int(a), int(b)] for a, b in E], 'farrel': [[int(a), int(b)] for a, b in Fr]}
    out = json.dumps(rec)
    print(json.dumps({k: rec[k] for k in rec if k not in ('vertices', 'edges', 'farrel')}))
    if len(sys.argv) > 4: open(sys.argv[4], 'w').write(out)

