"""Exact feasibility via violated disjunction branching on shortest paths."""


def dc(pairs, mat):
    big = 10**1000
    costs = [
        [
            [max(mat[u][j] - mat[u][i], mat[v][j] - mat[v][i]) - 1 for j in range(5)]
            for u, v in pairs
        ]
        for i in range(5)
    ]
    # Retain componentwise minimal disjunctive bounds only.
    groups = []
    for i, rs in enumerate(costs):
        active = []
        for a in rs:
            if any(all(u <= v for u, v in zip(b, a, strict=True)) for b in active):
                continue
            active = [b for b in active if not all(u <= v for u, v in zip(a, b, strict=True))]
            active.append(a)
        groups.extend((i, row) for row in active)
    calls = 0

    def search(d, items):
        nonlocal calls
        calls += 1
        if calls >= 1000:
            raise ValueError("limit")
        w = [min(v) for v in d]
        undecided = []
        chosen = None
        key = None
        for i, row in items:
            if any(d[i][j] <= row[j] for j in range(5) if i != j):
                continue
            options = [j for j in range(5) if i != j and d[j][i] >= -row[j]]
            if not options:
                return None
            undecided.append((i, row))
            gap = min(w[i] - w[j] - row[j] for j in options)
            if gap <= 0:
                continue
            if key is None or (len(options), -gap) < key:
                key = (len(options), -gap)
                chosen = (i, row, options)
        if chosen is None:
            return w
        i, row, options = chosen
        for j in sorted(options, key=lambda j: w[i] - w[j] - row[j]):
            u = row[j]
            c = [[min(d[a][b], d[a][i] + u + d[j][b]) for b in range(5)] for a in range(5)]
            result = search(c, undecided)
            if result is not None:
                return result
        return None

    d = [[big if i != j else 0 for j in range(5)] for i in range(5)]
    try:
        return search(d, groups)
    except (ValueError, RecursionError):
        return None
