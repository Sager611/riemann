import itertools, collections
V = list(itertools.combinations(range(5), 2))
adj = lambda a, b: not set(a) & set(b)
E = [(a, b) for a, b in itertools.combinations(V, 2) if adj(a, b)]
cls = lambda e: (set(range(5)) - set(e[0]) - set(e[1])).pop()
by = collections.defaultdict(list)
for e in E: by[cls(e)].append(e)
res = []
for choice in itertools.product(*[by[c] for c in range(5)]):
    pts = sorted(set(p for e in choice for p in e))
    ind = [(a, b) for a, b in itertools.combinations(pts, 2) if adj(a, b)]
    if len(ind) == 5: res.append((choice, pts))
def canon(pts, edges):
    best = None
    for perm in itertools.permutations(range(5)):
        f = lambda v: tuple(sorted((perm[v[0]], perm[v[1]])))
        key = (tuple(sorted(f(p) for p in pts)), tuple(sorted(tuple(sorted((f(a), f(b)))) for a, b in edges)))
        if best is None or key < best: best = key
    return best
types = collections.Counter(); ex = {}
for choice, pts in res:
    k = canon(pts, choice); types[k] += 1; ex.setdefault(k, (choice, pts))
print('valid choices', len(res), 'of', 3 ** 5, '; types up to S5:', len(types))
for k, cnt in types.items():
    choice, pts = ex[k]
    deg = collections.Counter(p for e in choice for p in e)
    print(cnt, 'npts', len(pts), 'degree sequence', sorted(deg.values(), reverse=True), 'example', [(''.join(map(str, a)), ''.join(map(str, b))) for a, b in choice])
