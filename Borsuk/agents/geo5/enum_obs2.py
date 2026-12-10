"""enum_obs2.py (agent geo5): as enum_obs.py, but graphs (connected, K5-free, with automorphisms) are read from a JSON file made by
export_graphs.py (no networkx needed; remote).  Usage: enum_obs2.py GRAPHS.json M OUT.jsonl [I0 I1] (graph index range)."""
import sys, json, itertools, time
sys.path.insert(0, '.')
from enum_obs import colourings, covers, mmcs


def run_graph(g, m):
    k = 1 + max(max(e) for e in g['edges']); E = [tuple(e) for e in g['edges']]
    cols = colourings(k, E); cover, full = covers(k, m, cols)
    sols = mmcs(k * m, cover, full, m, m == 5)
    found = []
    if sols:
        ecov = {e: covers(k, m, colourings(k, [f for f in E if f != e])) for e in E}
        perms = list(itertools.permutations(range(m))); seen = set()
        for S in sols:
            ok = True
            for e in E:
                ce, fe = ecov[e]; u = 0
                for x in S: u |= ce[x]
                if u == fe: ok = False; break
            if not ok: continue
            F = [frozenset(a for a in range(m) if v * m + a in S) for v in range(k)]
            best = None
            for au in g['auts']:
                for pm in perms:
                    img = [None] * k
                    for v in range(k): img[au[v]] = tuple(sorted(pm[a] for a in F[v]))
                    key = tuple(img)
                    if best is None or key < best: best = key
            if best in seen: continue
            seen.add(best); found.append(best)
    deg = [sum(1 for e in E if v in e) for v in range(k)]
    recs = []
    for key in found:
        Ls = [[c for c in range(5) if c not in key[v]] for v in range(k)]
        assert all(len(Ls[v]) <= deg[v] for v in range(k))
        recs.append({'k': k, 'm': m, 'gid': g['gid'], 'edges': [list(e) for e in E], 'F': [list(t) for t in key], 'deg': deg, 'lists': Ls, 'omega': g['omega']})
    return recs, len(cols), len(sols)


if __name__ == '__main__':
    G = json.load(open(sys.argv[1])); M = int(sys.argv[2]); OUT = sys.argv[3]
    i0, i1 = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, len(G))
    with open(OUT, 'w') as fo:
        for i in range(i0, min(i1, len(G))):
            t0 = time.time(); recs, nc, ns = run_graph(G[i], M)
            for r in recs: fo.write(json.dumps(r) + '\n')
            fo.flush(); print('graph', i, 'gid', G[i]['gid'], 'colourings', nc, 'mts', ns, 'kept', len(recs), '%.1fs' % (time.time() - t0), flush=True)

