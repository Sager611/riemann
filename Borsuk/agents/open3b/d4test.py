"""d4test.py - falsification test for Lemma D4 ('some non-contact point has <= 4 diametral partners') on 600-cell / 24-cell
subsets at the crux scale (open3b).  Vertices u on S^3, scaled by R = 1/sqrt3: diametral <=> <u,v> = -1/2; admissible <=> all
<u,v> >= -1/2.  Search maximal admissible subsets containing a great triangle, maximising the minimum 120-degree degree."""
import itertools, numpy as np
rng = np.random.default_rng(0)
phi = (1 + 5 ** 0.5) / 2
def cell600():
    V = []
    for i in range(4):
        for s in (1, -1):
            v = np.zeros(4); v[i] = s; V.append(v)
    for s in itertools.product((0.5, -0.5), repeat=4): V.append(np.array(s))
    base = [phi / 2, 0.5, 1 / (2 * phi), 0.0]
    evens = [p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evens:
        for s in itertools.product((1, -1), repeat=3):
            v = np.zeros(4); vals = [base[0] * s[0], base[1] * s[1], base[2] * s[2], 0.0]
            for k in range(4): v[p[k]] = vals[k]
            V.append(v)
    V = np.unique(np.round(np.array(V), 12), axis=0); return V
def cell24():
    V = []
    for i, j in itertools.combinations(range(4), 2):
        for s, t in itertools.product((1, -1), repeat=2):
            v = np.zeros(4); v[i] = s; v[j] = t; V.append(v / np.sqrt(2))
    return np.array(V)
for name, V in (('600-cell', cell600()), ('24-cell', cell24())):
    G = V @ V.T; n = len(V)
    far = G < -0.5 - 1e-9; dia = np.abs(G + 0.5) < 1e-9
    print(name, n, 'vertices; 120-deg degree', int(dia[0].sum()), 'far degree', int(far[0].sum()))
    # great triangles: u, v, w with pairwise -1/2 and u+v+w = 0
    tris = [(a, b, c) for a in range(n) for b in np.flatnonzero(dia[a]) if b > a for c in np.flatnonzero(dia[a] & dia[b]) if c > b and np.allclose(V[a] + V[b] + V[c], 0)]
    print('  great triangles:', len(tris))
    best = (-1, None)
    for trial in range(3000):
        t = tris[rng.integers(len(tris))]; S = set(t); order = rng.permutation(n)
        for v in order:
            if v in S: continue
            if not any(far[v, s] for s in S): S.add(v)
        S = np.array(sorted(S)); deg = dia[np.ix_(S, S)].sum(1)
        noncontact = [i for i, s in enumerate(S) if s not in t]
        md = int(deg[noncontact].min()) if noncontact else 99
        # iterative pruning: remove non-contact vertices of degree <= 4 (degeneracy check)
        alive = set(S.tolist()); changed = True
        while changed:
            changed = False
            for s in list(alive):
                if s in t: continue
                d = sum(1 for u in alive if dia[s, u])
                if d <= 4: alive.discard(s); changed = True
        core = len(alive) - 3
        if core > best[0]: best = (core, (len(S), md, t))
    print(f'  max over trials of (non-contact 5-core size): {best[0]}   (subset size {best[1][0]}, min non-contact degree {best[1][1]})')

