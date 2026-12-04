"""enum_obs.py (agent geo5): exact census of minimal inconsistent list-colour constraint systems.
A system (H, F): connected graph H on k point-vertices, far sets F(v) subset of [m] (anchored colours 0..m-1; colours m..4 free,
always allowed), list L(v) = [5] - F(v).  It is an OBSTRUCTION if H has no proper 5-colouring c with c(v) in L(v) for all v.
It is MINIMAL (constraint-critical) if (b) no anchored colour can be added to any list (F is a minimal transversal of the family
{(v, c(v)) : c(v) < m} over proper colourings c) and (a) H - e is L-colourable for every edge e.
Enumeration: graphs from the networkx atlas (connected, K5-free since a near-diametral K5 is impossible in Open5, S2), minimal
transversals by MMCS over bitsets of proper colourings (m = 5: F(v) != [5] pruned inside MMCS, S0), (a) by bitsets, canonical
form under Aut(H) x S_m.  Output one JSON line per system.
Usage: enum_obs.py KMIN KMAX M OUT.jsonl [GMIN GMAX]"""
import sys, json, itertools, time


def colourings(n, E):
    adj = [[] for _ in range(n)]
    for a, b in E: adj[max(a, b)].append(min(a, b))
    out = []; col = [0] * n
    def rec(i):
        if i == n: out.append(tuple(col)); return
        for c in range(5):
            if all(col[j] != c for j in adj[i]): col[i] = c; rec(i + 1)
    rec(0); return out


def covers(k, m, cols):
    cov = [0] * (k * m)
    for i, c in enumerate(cols):
        bit = 1 << i
        for v in range(k):
            if c[v] < m: cov[v * m + c[v]] |= bit
    return cov, (1 << len(cols)) - 1


def mmcs(nel, cover, full, m, forbid_full):
    res = []
    def rec(S, crit, cand, uncov):
        if uncov == 0: res.append(list(S)); return
        h = uncov & -uncov
        C = [e for e in cand if cover[e] & h]
        if not C: return
        cand2 = [e for e in cand if not (cover[e] & h)]
        for e in C:
            ok = True
            if forbid_full:
                v = e // m
                if sum(1 for f in S if f // m == v) == m - 1: ok = False
            ncrit = {}
            if ok:
                for f in S:
                    c2 = crit[f] & ~cover[e]
                    if c2 == 0: ok = False; break
                    ncrit[f] = c2
            if ok:
                ncrit[e] = cover[e] & uncov
                rec(S + [e], ncrit, cand2, uncov & ~cover[e])
            cand2 = cand2 + [e]
    rec([], {}, list(range(nel)), full)
    return res


def run(k, m, fo, gmin=0, gmax=10 ** 9):
    import networkx as nx
    graphs = [g for g in nx.graph_atlas_g() if g.number_of_nodes() == k and nx.is_connected(g)]
    total = 0
    for gi, g in enumerate(graphs):
        if gi < gmin or gi >= gmax: continue
        omega = max(len(c) for c in nx.find_cliques(g))
        if omega >= 5: continue
        t0 = time.time()
        E = [tuple(sorted(map(int, e))) for e in g.edges()]
        cols = colourings(k, E)
        cover, full = covers(k, m, cols)
        sols = mmcs(k * m, cover, full, m, m == 5)
        found = []
        if sols:
            ecov = {}
            for e in E:
                ce, fe = covers(k, m, colourings(k, [f for f in E if f != e])); ecov[e] = (ce, fe)
            auts = list(nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter())
            perms = list(itertools.permutations(range(m)))
            seen = set()
            for S in sols:
                ok = True
                for e in E:
                    ce, fe = ecov[e]; u = 0
                    for x in S: u |= ce[x]
                    if u == fe: ok = False; break
                if not ok: continue
                F = [frozenset(a for a in range(m) if v * m + a in S) for v in range(k)]
                best = None
                for au in auts:
                    for pm in perms:
                        img = [None] * k
                        for v in range(k): img[au[v]] = tuple(sorted(pm[a] for a in F[v]))
                        key = tuple(img)
                        if best is None or key < best: best = key
                if best in seen: continue
                seen.add(best); found.append(best)
        deg = [g.degree(v) for v in range(k)]
        for key in found:
            Ls = [[c for c in range(5) if c not in key[v]] for v in range(k)]
            assert all(len(Ls[v]) <= deg[v] for v in range(k)), 'criticality degree condition violated'
            rec = {'k': k, 'm': m, 'gid': gi, 'edges': [list(e) for e in E], 'F': [list(t) for t in key], 'deg': deg,
                   'lists': Ls, 'omega': omega}
            fo.write(json.dumps(rec) + '\n'); total += 1
        fo.flush()
        print('k', k, 'graph', gi, 'edges', len(E), 'omega', omega, 'colourings', len(cols), 'mts', len(sols), 'kept', len(found), '%.1fs' % (time.time() - t0), flush=True)
    return total


if __name__ == '__main__':
    KMIN, KMAX, M, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    gmin, gmax = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 10 ** 9)
    with open(OUT, 'w') as fo:
        for k in range(KMIN, KMAX + 1):
            t = run(k, M, fo, gmin, gmax); print('k', k, 'obstructions', t, flush=True)

