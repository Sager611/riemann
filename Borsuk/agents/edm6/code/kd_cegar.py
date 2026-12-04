#!/usr/bin/env python3
"""edm6 kd_cegar.py: lazy CEGAR for N-point sets in R^d with alpha <= 3 (counting route), any d in {4,5,6}.
Base (eager, all valid for the diameter graph of a set of N distinct points of diameter 1 in R^d, alpha <= 3, no K_{d+1}):
  alpha <= 3; K_{d+1}-free (Theorem B); a K4 on {0,1,2,3} (Ramsey R(4,4) = 18 <= N, or assumed); deg >= N-1-(2d+2) (Theorem A);
  for co-matching K with s = d - |K| = 3 (common neighbourhood on S^3 of radius > 1/sqrt2): |N(K)| <= 12 (Kupavskii chi <= 4,
  alpha <= 3)  [d = 4: K = a vertex; d = 5: K = a pair; d = 6: K = a triple with >= 2 edges];
  lex symmetry breaking (rows i, i+1 inside {0..3} and inside {4..N-1}; lex-leader of (i i+1) in row-major order).
Lazy: every model is screened exactly by Lemma Lambda' (comatch_screen.screen at n = d), Kupavskii–Polyanskii (two K_d share
>= d-2 vertices) and Schur (#K_d <= N); a violation gives a monotone blocking clause (the edges of the violating pattern);
a model passing everything is a SURVIVOR (written to OUT) and blocked by its full edge assignment.
Usage: kd_cegar.py d N MAXITER OUT.jsonl [--nok4] [--log LOG.jsonl] [--cnf FINAL.cnf]
--log: every added clause with its justification (KP / Schur / Lambda' pattern / survivor), checked by kd_col_check.py;
--cnf: on UNSAT, write base + all added clauses as DIMACS (for kissat + drat-trim)."""
import sys, json, itertools, time, runpy, os
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
t0 = time.time()
d, N, MAXITER, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
NOK4 = '--nok4' in sys.argv
FIX = int(sys.argv[sys.argv.index('--fixclique') + 1]) if '--fixclique' in sys.argv else 4   # clique fixed on {0..FIX-1}
here = os.path.dirname(os.path.abspath(__file__))
argv0 = sys.argv; sys.argv = ['cms', '/dev/null', str(d), '/dev/null', '--first']
CMS = runpy.run_path(os.path.join(here, 'comatch_screen.py')); sys.argv = argv0
screen, sub_adj, bipartite = CMS['screen'], CMS['sub_adj'], CMS['bipartite']
pool = IDPool(); cl = []
e = lambda a, b: pool.id(('e', min(a, b), max(a, b)))
V = range(N)
for Q in itertools.combinations(V, 4): cl.append([e(a, b) for a, b in itertools.combinations(Q, 2)])
for Q in itertools.combinations(V, d + 1): cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)])
if not NOK4:
    for a, b in itertools.combinations(range(FIX), 2): cl.append([e(a, b)])
lowdeg = N - 1 - (2 * d + 2)
if lowdeg > 0:
    for v in V: cl.extend(CardEnc.atleast(lits=[e(v, u) for u in V if u != v], bound=lowdeg, vpool=pool, encoding=EncType.seqcounter).clauses)
# s = 3 cardinality: co-matching K of size d - 3
j3 = d - 3
def mvar(K, x):
    key = ('m', K, x)
    if key not in pool.obj2id:
        cl.append([-e(x, q) for q in K] + [pool.id(key)])
    return pool.id(key)
n3 = 0
for K in itertools.combinations(V, j3):
    outs = [x for x in V if x not in K]
    lits = [mvar(K, x) for x in outs]
    card = CardEnc.atmost(lits=lits, bound=12, vpool=pool, encoding=EncType.seqcounter).clauses
    if j3 <= 2:
        cl.extend(card)                       # a vertex or any pair is co-matching
    else:                                     # j3 = 3: co-matching iff >= 2 of the 3 pairs are edges
        a, b, c = K; co = pool.id(('co3', K))
        for pat in (((a, b), (b, c)), ((a, b), (a, c)), ((a, c), (b, c))): cl.append([-e(*pr) for pr in pat] + [co])
        for c_ in card: cl.append(c_ + [-co])
    n3 += 1
def lex_geq(A, B):
    eq = None
    for a_, b_ in zip(A, B):
        cl.append(([-eq] if eq else []) + [a_, -b_])
        neq = pool.id(('lexeq', a_, b_, eq))
        if eq: cl.append([-neq, eq])
        cl.append([-neq, a_, -b_]); cl.append([-neq, -a_, b_])
        cl.append(([-eq] if eq else []) + [-a_, -b_, neq]); cl.append(([-eq] if eq else []) + [a_, b_, neq])
        eq = neq
for blk in ((range(0, FIX), range(FIX, N)) if not NOK4 else (range(0, N),)):
    for i in list(blk)[:-1]:
        ks = [kk for kk in V if kk not in (i, i + 1)]
        lex_geq([e(i, kk) for kk in ks], [e(i + 1, kk) for kk in ks])
print(json.dumps({'stage': 'base', 'd': d, 'N': N, 'vars': pool.top, 'clauses': len(cl), 's3_sets': n3, 'sec': round(time.time() - t0, 1)}), flush=True)
LOG = open(sys.argv[sys.argv.index('--log') + 1], 'w') if '--log' in sys.argv else None
CNF = sys.argv[sys.argv.index('--cnf') + 1] if '--cnf' in sys.argv else None
base_cl = [c_[:] for c_ in cl] if CNF else None
added = [] if CNF else None
EINV = {pool.id(('e', a, b)): (a, b) for a, b in itertools.combinations(V, 2)}
def log(rec, lits):
    if LOG is not None:
        rec['clause_edges'] = [[int(l > 0)] + list(EINV[abs(l)]) for l in lits]; LOG.write(json.dumps(rec) + '\n')
    if added is not None: added.append(lits)
def odd_cycle(a, mask):
    best = None
    verts = [i for i in range(len(a)) if mask >> i & 1]
    for s in verts:
        dist = {s: 0}; par = {s: None}; order = [s]
        for x in order:
            m_ = a[x] & mask
            while m_:
                low = m_ & -m_; y = low.bit_length() - 1; m_ ^= low
                if y not in dist: dist[y] = dist[x] + 1; par[y] = x; order.append(y)
                elif dist[y] == dist[x]:
                    px, py = [x], [y]
                    while par[px[-1]] is not None: px.append(par[px[-1]])
                    while par[py[-1]] is not None: py.append(par[py[-1]])
                    sy = set(py); lca = next(z for z in px if z in sy)
                    cyc = px[:px.index(lca) + 1] + list(reversed(py[:py.index(lca)]))
                    if best is None or len(cyc) < len(best): best = cyc
    return best
def cliques(adj, k):
    out = []
    def rec(Q, cand, start):
        if len(Q) == k: out.append(Q); return
        for v in range(start, N):
            if cand >> v & 1: rec(Q + [v], cand & adj[v], v + 1)
    rec([], (1 << N) - 1, 0); return out
out = open(OUT, 'w'); it = 0; surv = 0; types = {}
with Solver(name='cadical153', bootstrap_with=cl) as s:
    del cl
    while it < MAXITER:
        if not s.solve():
            print(json.dumps({'status': 'UNSAT', 'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
            if CNF:
                with open(CNF, 'w') as fo:
                    fo.write('p cnf %d %d\n' % (pool.top, len(base_cl) + len(added)))
                    for c_ in base_cl: fo.write(' '.join(map(str, c_)) + ' 0\n')
                    for c_ in added: fo.write(' '.join(map(str, c_)) + ' 0\n')
            break
        mdl = set(l for l in s.get_model() if l > 0); it += 1
        E = [(a, b) for a, b in itertools.combinations(V, 2) if e(a, b) in mdl]
        adj = [0] * N
        for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
        lits = None; just = None
        # Kupavskii–Polyanskii and Schur on K_d
        Kd = cliques(adj, d)
        for A_, B_ in itertools.combinations(Kd, 2):
            if len(set(A_) & set(B_)) <= d - 3:
                lits = [-e(a, b) for a, b in itertools.combinations(A_, 2)] + [-e(a, b) for a, b in itertools.combinations(B_, 2) if not (a in A_ and b in A_)]
                typ = 'KP'; just = {'type': 'KP', 'A': A_, 'B': B_}; break
        if lits is None and len(Kd) > N:
            es = {(a, b) for Q in Kd[:N + 1] for a, b in itertools.combinations(Q, 2)}
            lits = [-e(a, b) for a, b in es]; typ = 'Schur'; just = {'type': 'Schur', 'cliques': Kd[:N + 1]}
        if lits is None:
            viols, _ = screen(N, adj)
            if viols:
                vv = viols[0]; K = vv['K']; typ = vv['type']
                Kedges = [e(a, b) for a, b in itertools.combinations(K, 2) if adj[a] >> b & 1]
                cn = (1 << N) - 1
                for q in K: cn &= adj[q]
                for q in K: cn &= ~(1 << q)
                a_, verts = sub_adj(adj, cn)
                if typ == 'D:two_disjoint_odd_cycles':
                    S1 = sum(1 << verts.index(u) for u in vv['cert']); full = (1 << len(verts)) - 1
                    C1 = odd_cycle(a_, S1); C2 = odd_cycle(a_, full ^ S1)
                    W = [verts[i] for i in C1 + C2]
                    lits = [-l for l in Kedges] + [-e(q, u) for q in K for u in W] + [-e(verts[C[i]], verts[C[(i + 1) % len(C)]]) for C in (C1, C2) for i in range(len(C))]
                    just = {'type': typ, 'K': K, 'W': W, 'cycles': [[verts[i] for i in C1], [verts[i] for i in C2]]}
                else:
                    W = vv['cert'] if isinstance(vv['cert'], list) else verts
                    W = [u for u in W if isinstance(u, int)]
                    lits = [-l for l in Kedges] + [-e(q, u) for q in K for u in W] + [-e(a, b) for a, b in itertools.combinations(W, 2) if adj[a] >> b & 1]
                    just = {'type': typ, 'K': K, 'W': W}
        if lits is None:
            surv += 1; out.write(json.dumps({'nv': N, 'edges': E}) + '\n'); out.flush()
            Es = set(E); blk = [-e(a, b) if (a, b) in Es else e(a, b) for a, b in itertools.combinations(V, 2)]
            s.add_clause(blk); log({'type': 'survivor', 'edges': E}, blk)
            continue
        types[typ] = types.get(typ, 0) + 1
        s.add_clause(lits); log(just, lits)
        if it % 200 == 0: print(json.dumps({'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
    else:
        print(json.dumps({'status': 'MAXITER', 'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
