"""Compressed exact graph colouring for the 1,500-point test."""
import numpy as np
from numpy.typing import NDArray
from pysat.solvers import Cadical153
IntArray = NDArray[np.int64]

def distances(p: IntArray) -> IntArray:
    z = (p * p).sum(1)
    result=p@p.T
    result*=-2
    result+=z[:,None]
    result+=z
    return result


def graph(d: IntArray, t: int) -> list[int]:
    m = np.packbits(d > (t * 10000) ** 2, axis=1, bitorder="little")
    return [int.from_bytes(r, "little") for r in m]


def colorable(
    d: IntArray, t: int, limit: int = 3000, witness: list[int] | None = None
) -> tuple[str, int, int, int]:
    g = graph(d, t)
    n = len(g)
    order = sorted(range(n), key=lambda i: -g[i].bit_count())
    keep: list[int] = []
    for i in order:
        if g[i] and not any(g[i] & g[j] == g[i] for j in keep):
            keep.append(i)
    if not keep:
        if witness is not None:
            witness.extend([0]*n)
        return "S",0,0,0
    # A vertex without private neighbours can reuse its dominator's colour.
    clique: list[int] = []
    for i in keep:
        if all(g[i] >> j & 1 for j in clique):
            clique.append(i)
    keep = clique + [i for i in keep if i not in clique]
    if len(clique) > 5:
        return "U", len(keep), 0, 0
    k = len(keep)
    ind = {j: i * 5 + 1 for i, j in enumerate(keep)}
    with Cadical153() as sol:
        for i, j in enumerate(keep):
            x = ind[j]
            sol.add_clause(list(range(x, x + min(i + 1, 5))))
            if i < len(clique):
                sol.add_clause([x + i])
        # Every internal variable means a colour occurs below it.
        # Only the implications from child to parent are necessary.
        children: dict[int, tuple[int, int]] = {}
        members: dict[int, int] = {}
        common: dict[int, int] = {}
        union: dict[int, int] = {}

        def tree(ids: list[int]) -> int:
            if len(ids) == 1:
                i = ids[0]
                x = ind[i]
                members[x] = 1 << i
                common[x] = union[x] = g[i]
                return x
            u = max(ids, key=lambda i: d[i, ids[0]])
            v = max(ids, key=lambda i: d[i, u])
            ids.sort(key=lambda i: d[i, u] - d[i, v])
            h = len(ids) // 2
            left, right = tree(ids[:h]), tree(ids[h:])
            x = 5 * (k + len(children)) + 1
            children[x] = (left, right)
            members[x] = members[left] | members[right]
            common[x] = common[left] & common[right]
            union[x] = union[left] | union[right]
            for a in range(5):
                sol.add_clause([-left - a, x + a])
                sol.add_clause([-right - a, x + a])
            return x

        edges = 0

        def encode(a: int, b: int) -> None:
            nonlocal edges
            if union[a] & members[b] == 0:
                return
            if common[a] & members[b] == members[b]:
                edges += 1
                for c in range(5):
                    sol.add_clause([-a - c, -b - c])
                return
            if a == b:
                lft, rgt = children[a]
                encode(lft, lft)
                encode(rgt, rgt)
                encode(lft, rgt)
                return
            if members[a].bit_count() < members[b].bit_count():
                a, b = b, a
            for y in children[a]:
                encode(y, b)

        root = tree(keep[:])
        encode(root, root)
        sol.conf_budget(limit)
        val = sol.solve_limited()
        if val is True and witness is not None:
            pos = {u for u in sol.get_model() if u > 0}
            labels = {j: next(k for k in range(5) if ind[j] + k in pos) for j in keep}
            for i in range(n):
                if i not in labels:
                    labels[i] = labels[next(j for j in keep if g[i] & g[j] == g[i])] if g[i] else 0
                witness.append(labels[i])
        return (
            ("?" if val is None else "S" if val else "U"),
            k,
            edges,
            sol.accum_stats()["conflicts"],
        )
