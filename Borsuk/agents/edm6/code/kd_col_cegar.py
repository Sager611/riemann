#!/usr/bin/env python3
"""edm6 kd_col_cegar.py: (d+2)-chromatic diameter graphs with alpha <= 3 on N points in R^d, by CEGAR over colourings + Lambda'.
Base (valid for G = G(Y), Y = vertex set of a (d+2)-critical subgraph of the diameter graph of a finite X in R^d with
alpha <= 3 and no K_{d+1}): alpha <= 3; K_{d+1}-free; min degree >= d+1 (criticality) and >= N-1-(2d+2) (Theorem A);
lex symmetry breaking over all vertices (lex-leader of adjacent transpositions, row-major order).
Lazy: (i) a (d+1)-colouring of the model -> clause 'some colour class contains an edge';
(ii) Lemma Lambda' (comatch_screen.screen, n = d), Kupavskii–Polyanskii (two K_d share >= d-2), Schur (#K_d <= N): monotone
blocking clauses.  A model that is not (d+1)-colourable and passes (ii) is a SURVIVOR (written to OUT, blocked exactly).
Usage: kd_col_cegar.py d N MAXITER OUT.jsonl [--log LOG.jsonl] [--cnf FINAL.cnf]
--log: every added clause with its justification (colouring / KP / Schur / Lambda' pattern / survivor), for kd_col_check.py;
--cnf: on UNSAT, write base + all added clauses as DIMACS (for kissat + drat-trim)."""
import sys, json, itertools, time, runpy, os
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
t0 = time.time()
d, N, MAXITER, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
K = d + 1   # colours
here = os.path.dirname(os.path.abspath(__file__))
argv0 = sys.argv; sys.argv = ['cms', '/dev/null', str(d), '/dev/null', '--first']
CMS = runpy.run_path(os.path.join(here, 'comatch_screen.py')); sys.argv = argv0
screen, sub_adj = CMS['screen'], CMS['sub_adj']
pool = IDPool(); cl = []
e = lambda a, b: pool.id(('e', min(a, b), max(a, b)))
V = range(N)
for Q in itertools.combinations(V, 4): cl.append([e(a, b) for a, b in itertools.combinations(Q, 2)])
for Q in itertools.combinations(V, d + 1): cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)])
# Theorem A: alpha <= 2 => chi <= d+1, so a (d+2)-chromatic diameter graph has an independent triple (aux t(T) -> T independent)
tvars = []
for T in itertools.combinations(V, 3):
    t = pool.id(('t3', T)); tvars.append(t)
    for a, b in itertools.combinations(T, 2): cl.append([-t, -e(a, b)])
cl.append(tvars)
lowdeg = max(d + 1, N - 1 - (2 * d + 2))
for v in V: cl.extend(CardEnc.atleast(lits=[e(v, u) for u in V if u != v], bound=lowdeg, vpool=pool, encoding=EncType.seqcounter).clauses)
def lex_geq(A, B):
    eq = None
    for a_, b_ in zip(A, B):
        cl.append(([-eq] if eq else []) + [a_, -b_])
        neq = pool.id(('lexeq', a_, b_, eq))
        if eq: cl.append([-neq, eq])
        cl.append([-neq, a_, -b_]); cl.append([-neq, -a_, b_])
        cl.append(([-eq] if eq else []) + [-a_, -b_, neq]); cl.append(([-eq] if eq else []) + [a_, b_, neq])
        eq = neq
for i in range(N - 1):
    ks = [kk for kk in V if kk not in (i, i + 1)]
    lex_geq([e(i, kk) for kk in ks], [e(i + 1, kk) for kk in ks])
print(json.dumps({'stage': 'base', 'd': d, 'N': N, 'vars': pool.top, 'clauses': len(cl), 'sec': round(time.time() - t0, 1)}), flush=True)
LOG = open(sys.argv[sys.argv.index('--log') + 1], 'w') if '--log' in sys.argv else None
CNF = sys.argv[sys.argv.index('--cnf') + 1] if '--cnf' in sys.argv else None
base_cl = [c_[:] for c_ in cl] if CNF else None
added = [] if CNF else None
def eid_inv():
    return {pool.id(('e', a, b)): (a, b) for a, b in itertools.combinations(V, 2)}
EINV = eid_inv()
def log(rec, lits):
    if LOG is not None:
        rec['clause_edges'] = [[int(l > 0)] + list(EINV[abs(l)]) for l in lits]; LOG.write(json.dumps(rec) + '\n')
    if added is not None: added.append(lits)
def colour(adj):
    s = Solver(name='cadical153'); x = lambda v, c: v * K + c + 1
    for v in V: s.add_clause([x(v, c) for c in range(K)])
    for a in V:
        for b in range(a + 1, N):
            if adj[a] >> b & 1:
                for c in range(K): s.add_clause([-x(a, c), -x(b, c)])
    if not s.solve(): s.delete(); return None
    m = set(l for l in s.get_model() if l > 0); s.delete()
    return [next(c for c in range(K) if x(v, c) in m) for v in V]
def odd_cycle(a, mask):
    best = None
    verts = [i for i in range(len(a)) if mask >> i & 1]
    for s0 in verts:
        dist = {s0: 0}; par = {s0: None}; order = [s0]
        for x_ in order:
            m_ = a[x_] & mask
            while m_:
                low = m_ & -m_; y = low.bit_length() - 1; m_ ^= low
                if y not in dist: dist[y] = dist[x_] + 1; par[y] = x_; order.append(y)
                elif dist[y] == dist[x_]:
                    px, py = [x_], [y]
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
        col = colour(adj); lits = None
        just = None
        if col is not None:
            lits = [e(a, b) for a, b in itertools.combinations(V, 2) if col[a] == col[b]]; typ = 'colouring'; just = {'type': 'colouring', 'col': col}
        if lits is None:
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
                vv = viols[0]; Kk = vv['K']; typ = vv['type']
                Kedges = [e(a, b) for a, b in itertools.combinations(Kk, 2) if adj[a] >> b & 1]
                cn = (1 << N) - 1
                for q in Kk: cn &= adj[q]
                for q in Kk: cn &= ~(1 << q)
                a_, verts = sub_adj(adj, cn)
                if typ == 'D:two_disjoint_odd_cycles':
                    S1 = sum(1 << verts.index(u) for u in vv['cert']); full = (1 << len(verts)) - 1
                    C1 = odd_cycle(a_, S1); C2 = odd_cycle(a_, full ^ S1)
                    W = [verts[i] for i in C1 + C2]
                    lits = [-l for l in Kedges] + [-e(q, u) for q in Kk for u in W] + [-e(verts[C[i]], verts[C[(i + 1) % len(C)]]) for C in (C1, C2) for i in range(len(C))]
                    just = {'type': typ, 'K': Kk, 'W': W, 'cycles': [[verts[i] for i in C1], [verts[i] for i in C2]]}
                else:
                    W = vv['cert'] if isinstance(vv['cert'], list) else verts
                    W = [u for u in W if isinstance(u, int)]
                    lits = [-l for l in Kedges] + [-e(q, u) for q in Kk for u in W] + [-e(a, b) for a, b in itertools.combinations(W, 2) if adj[a] >> b & 1]
                    just = {'type': typ, 'K': Kk, 'W': W}
        if lits is None:
            surv += 1; out.write(json.dumps({'nv': N, 'edges': E}) + '\n'); out.flush()
            Es = set(E); blk = [-e(a, b) if (a, b) in Es else e(a, b) for a, b in itertools.combinations(V, 2)]
            s.add_clause(blk); log({'type': 'survivor', 'edges': E}, blk)
            continue
        types[typ] = types.get(typ, 0) + 1
        s.add_clause(lits); log(just, lits)
        if it % 500 == 0: print(json.dumps({'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
    else:
        print(json.dumps({'status': 'MAXITER', 'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
