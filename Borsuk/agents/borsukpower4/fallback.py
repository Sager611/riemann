"""Dual SAT for the offset decision, with exact negative-cycle cuts."""

from itertools import permutations

from pysat.solvers import Cadical153

from policy import CYC, paths


def decide(pairs, mat, q):
    n = len(pairs)
    cost = [
        [[min(mat[u][i] - mat[u][j], mat[v][i] - mat[v][j]) for j in range(5)] for u, v in pairs]
        for i in range(5)
    ]
    # Only Pareto maximal singleton rows can help.
    pools = []
    for i in range(5):
        used = []
        for a, row in enumerate(cost[i]):
            if any(all(h >= t for h, t in zip(cost[i][b], row, strict=True)) for b in used):
                continue
            used = [
                b for b in used if not all(t >= h for h, t in zip(cost[i][b], row, strict=True))
            ]
            used.append(a)
        pools.append(used)
    with Cadical153() as sol:

        def var(i, a):
            return i * n + a + 1

        for i in range(5):
            sol.add_clause([var(i, a) for a in pools[i]])
        for i, j in permutations(range(5), 2):
            if i >= j:
                continue
            for a in pools[i]:
                for b in pools[j]:
                    if cost[i][a][j] + cost[j][b][i] < 0:
                        sol.add_clause([-var(i, a), -var(j, b)])
        for turn in range(1000):
            if not sol.solve():
                return None
            m = set(sol.get_model())
            r = [next(a for a in pools[i] if var(i, a) in m) for i in range(5)]
            c = [cost[i][r[i]] for i in range(5)]
            bad = [
                cycle
                for cycle in CYC
                if sum(c[i][j] for i, j in zip(cycle, cycle[1:] + cycle[:1], strict=True)) < 0
            ]
            if not bad:
                return -1, paths(list(zip(*c, strict=True))), pairs[r].tolist()
            for group in bad:
                sol.add_clause([-var(i, r[i]) for i in group])
    return None
