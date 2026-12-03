"""residual.py (agent t4dep, review 1613): what do the five contacts buy on the RESIDUAL graph H = G_T(K) - separator?
For each exact blocker (and the Petersen set) and T in {0.99, 0.95, v + 0.003} (v = the set's COL value from o5adm, floored at 0.5/0.8):
 (a) contacts as separator (SEP-1 types F(x) = far contacts; SEP-1c lists): R2 = "residual vertices with the same far-contact set F,
     |F| >= 2, are pairwise non-adjacent": violations, and violations where W2' predicts independence (must be 0: W2' is proved);
 (b) a GENERIC separator: 5 random non-contact points of K (3 seeds) precoloured 0..4, lists/types relative to them: R2 violations;
 (c) the list-degenerate core (iteratively delete x with deg_H(x) < |L(x)|): size, list-size histogram, share of |L| >= 4,
     for the contacts and for the generic separators; and the no-contact baseline (5-core of G_T(K) with all lists of size 5).
Usage: residual.py CHUNK NCHUNK OUT.jsonl"""
import sys, os, json, itertools, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
CH, NCH, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
COL = {}
for f in glob.glob(os.path.join(here, '..', 'aws', 'o5adm', '*.jsonl')):
    for line in open(f):
        try: d = json.loads(line); COL[d['name']] = float(d['col'])
        except Exception: pass
ONLY = [t for t in os.environ.get('RS_ONLY', '').split(',') if t]
sets = [(B['name'], B['Xf'], B['rf']) for B in blockers.load_all() if not ONLY or B['name'] in ONLY]
for c in ((0.625, 0.63) if not ONLY or 'petersen' in ONLY else ()):   # Petersen set K_c (low5): contacts c(e_a - 1/5), z_jk = -(e_j + e_k - 2/5)/2
    e = np.eye(5); P = c * (e - 0.2); Z = np.array([-0.5 * (e[j] + e[k] - 0.4) for j, k in itertools.combinations(range(5), 2)])
    sets.append(('petersen_c%.3f' % c, np.vstack([P, Z]) @ blockers.BH, 0.8 * c * c))
def colval(D):
    from pysat.solvers import Cadical153
    n = len(D); I, J = np.nonzero(np.triu(D >= 0.5, 1)); d = D[I, J]; o = np.argsort(-d); I, J, d = I[o], J[o], d[o]
    def ok(k):
        s = Cadical153(); v = lambda i, c: 5 * i + c + 1
        for i in range(n): s.add_clause([v(i, c) for c in range(5)])
        for a, b in zip(I[:k], J[:k]):
            for c in range(5): s.add_clause([-v(int(a), c), -v(int(b), c)])
        res = s.solve(); s.delete(); return res
    lo, hi = 0, len(d)
    if ok(hi): return 0.5
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid): lo = mid
        else: hi = mid
    return float(d[lo])
def peel(adj, L, verts):
    alive = set(verts); deg = {x: sum(1 for y in adj[x] if y in alive) for x in alive}; changed = True
    while changed:
        changed = False
        for x in list(alive):
            if deg[x] < len(L[x]):
                alive.discard(x); changed = True
                for y in adj[x]:
                    if y in alive: deg[y] -= 1
    return alive
def analyse(X, sep, T, lam=None, P=None, r=None):
    n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T; np.fill_diagonal(far, False)
    res = [i for i in range(n) if i not in sep]
    F = {x: tuple(a for a, s in enumerate(sep) if far[x, s]) for x in res}
    # SEP-1c clusters among the separator points (delta = 1/2) -> lists
    cl = list(range(5))
    for _ in range(5):
        for a in range(5):
            for b in range(5):
                if D[sep[a], sep[b]] < 0.5: cl[a] = cl[b] = min(cl[a], cl[b])
    CLU = sorted(set(cl)); FREE = list(range(len(CLU), 5))
    L = {x: FREE + [CLU.index(c) for c in CLU if not any(far[x, sep[a]] for a in range(5) if cl[a] == c)] for x in res}
    adj = {x: [int(y) for y in np.nonzero(far[x])[0] if y in F] for x in res}
    viol = 0; viol_w2 = 0; short = sum(1 for x in res if len(F[x]) >= 2)
    for x in res:
        if len(F[x]) < 2: continue
        for y in adj[x]:
            if y > x and F[y] == F[x]:
                viol += 1
                if lam is not None:
                    Fl = list(F[x]); LF = lam[Fl].sum(); q = np.linalg.norm(lam[Fl] @ P[Fl])
                    if LF * (T * T - 2 * r) > np.sqrt(max(4 * r - T * T, 0)) * q + 1e-12: viol_w2 += 1
    core = peel(adj, L, res); hist = np.bincount([len(L[x]) for x in core], minlength=6).tolist()
    def comps(vs):                                   # connected components of the far graph on vs, with bipartiteness
        vs = set(vs); seen = {}; out = []
        for s0 in vs:
            if s0 in seen: continue
            seen[s0] = 0; st = [s0]; size = 0; bip = True
            while st:
                u = st.pop(); size += 1
                for w in adj[u]:
                    if w not in vs: continue
                    if w not in seen: seen[w] = 1 - seen[u]; st.append(w)
                    elif seen[w] == seen[u]: bip = False
            out.append((size, bip))
        return out
    cr = comps(res); cc = comps(core)
    big = [c for c in cr if c[0] > 1]
    return {'resid': len(res), 'short_list_vertices': short, 'R2_viol': viol, 'R2_viol_where_W2_predicts': viol_w2,
            'resid_components_nontrivial': len(big), 'resid_largest_component': max([c[0] for c in cr], default=0),
            'resid_nontrivial_bipartite': sum(1 for c in big if c[1]),
            'core': len(core), 'core_list_hist': hist, 'core_share_L>=4': round((hist[4] + hist[5]) / max(1, len(core)), 3),
            'core_edges': sum(1 for x in core for y in adj[x] if y in core and y > x),
            'core_components': len(cc), 'core_bipartite_components': sum(1 for c in cc if c[1])}
out = open(OUT, 'a')
for idx, (name, X, r) in enumerate(sets):
    if idx % NCH != CH: continue
    X = np.asarray(X, float); n = len(X); P = X[:5]
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
    v = COL.get(name)
    if v is None: v = colval(D)
    for T in sorted(set([0.99, 0.95, round(v + 0.003, 4)]), reverse=True):
        rec = {'set': name, 'n': n, 'r': round(r, 5), 'T': T, 'v': v}
        rec['contacts'] = analyse(X, list(range(5)), T, lam, P, r)
        far = D >= T; np.fill_diagonal(far, False); adjall = {i: [int(j) for j in np.nonzero(far[i])[0]] for i in range(n)}
        rec['no_contact_5core'] = len(peel(adjall, {i: [0, 1, 2, 3, 4] for i in range(n)}, range(n)))
        rng = np.random.default_rng(7 + idx); gens = []
        for s in range(3):
            if n - 5 < 5: break
            S = list(rng.choice(np.arange(5, n), size=5, replace=False))
            gens.append(analyse(X, [int(t) for t in S], T))
        rec['generic'] = gens
        out.write(json.dumps(rec) + '\n'); out.flush()
        print(json.dumps({'set': name, 'T': T, 'R2_viol': rec['contacts']['R2_viol'], 'core': rec['contacts']['core'],
                          'core_share_L>=4': rec['contacts']['core_share_L>=4'], 'gen_R2_viol': [g['R2_viol'] for g in gens]}), flush=True)
