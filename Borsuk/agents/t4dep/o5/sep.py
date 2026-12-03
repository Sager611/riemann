"""sep.py (agent t4dep, Open5 scope, review 1113): SEPARATOR + LIST-COLOURING EXTENSION rules on the near-diameter graph G_T(K).
Rule SEP-1 (contact separator): contact p_a gets colour a; every other point x gets the boundary list L(x) = {a : |x - p_a| < T}
(colours of the contacts it is NOT near-diametral to); the components of G_T(K) - {contacts} are list-coloured from these lists (SAT).
Reports per set: max number of contacts a point is near-diametral to, list-size histogram, component sizes of G_T - contacts,
L-colourability (and plain 5-colourability of G_T for comparison).  Sets: blockers.py names, or .npy files (contacts first).
Usage: sep.py T OUT.jsonl [NAME|FILE.npy ...]   (no names: all 95 blockers)"""
import sys, os, json, time
import numpy as np
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
def components(n, E):
    par = list(range(n))
    def f(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for a, b in E: par[f(a)] = f(b)
    comp = {}
    for v in range(n): comp.setdefault(f(v), []).append(v)
    return list(comp.values())


def list_colour(vs, E, L):
    """SAT: colour vertices vs from lists L[v] (subsets of range(5)) so that no edge in E is monochromatic; returns colouring or None"""
    idx = {v: i for i, v in enumerate(vs)}; s = Cadical153(); var = lambda v, c: 5 * idx[v] + c + 1
    for v in vs:
        if not L[v]: s.delete(); return None
        s.add_clause([var(v, c) for c in L[v]])
        for c in range(5):
            if c not in L[v]: s.add_clause([-var(v, c)])
    for a, b in E:
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if not s.solve(): s.delete(); return None
    m = set(x for x in s.get_model() if x > 0); s.delete()
    return {v: next(c for c in range(5) if var(v, c) in m) for v in vs}


def analyse(name, X, T):
    n = len(X); D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(2), 0)); tol = 1e-9
    far = D >= T - tol; np.fill_diagonal(far, False)
    Fc = [sorted(int(a) for a in np.nonzero(far[x, :5])[0]) for x in range(n)]
    MERGE = float(os.environ.get('SC_MERGE', '0'))
    if MERGE > 0:      # SEP-1c: clusters of contacts closer than MERGE share an anchored colour; unused colours are free
        cl = list(range(5))
        for a in range(5):
            for b in range(a):
                if D[a, b] < MERGE: cl[a] = cl[b]; break
        clusters = sorted(set(cl)); colof = {c: i for i, c in enumerate(clusters)}; FREE = list(range(len(clusters), 5))
        L = [list(range(5)) if x < 5 else FREE + [colof[c] for c in clusters if not any(a in Fc[x] for a in range(5) if cl[a] == c)] for x in range(n)]
    else:
        L = [list(range(5)) if x < 5 else [a for a in range(5) if a not in Fc[x]] for x in range(n)]
    cc_far = [(a, b) for a in range(5) for b in range(a + 1, 5) if far[a, b]]
    E = [(int(a), int(b)) for a, b in zip(*np.nonzero(np.triu(far, 1))) if a >= 5 and b >= 5]
    comps = [c for c in components(n, E) if c[0] >= 5 or len(c) > 1]
    comps = [c for c in comps if all(v >= 5 for v in c)]
    ok = True; bad = []
    for c in comps:
        Ec = [(a, b) for a, b in E if a in c]
        if len(c) == 1 and L[c[0]]: continue
        col = list_colour(c, Ec, L)
        if col is None: ok = False; bad.append(len(c))
    nonc = range(5, n); hist = {k: sum(1 for x in nonc if len(L[x]) == k) for k in range(6)}
    sizes = sorted((len(c) for c in comps if len(c) > 1), reverse=True)
    return {'name': name, 'n': n, 'T': T, 'far_edges': int(far.sum() // 2), 'contact_contact_far': cc_far,
            'max_far_contacts': max((len(Fc[x]) for x in nonc), default=0), 'list_hist': hist, 'comp_sizes_top': sizes[:6],
            'ncomp_nontrivial': len(sizes), 'SEP1_ok': ok, 'failed_comp_sizes': bad}


if __name__ == '__main__':
    import blockers
    T = float(sys.argv[1]); OUT = sys.argv[2]; ARGS = sys.argv[3:]
    sets = []
    if not ARGS or any(not a.endswith('.npy') for a in ARGS):
        for B in blockers.load_all():
            if ARGS and B['name'] not in ARGS: continue
            sets.append((B['name'], B['Xf']))
    for a in ARGS:
        if a.endswith('.npy'): sets.append((os.path.basename(a), np.load(a)[:, :4]))
    with open(OUT, 'a') as fo:
        for name, X in sets:
            rec = analyse(name, X, T); print(json.dumps(rec), flush=True); fo.write(json.dumps(rec) + '\n')
