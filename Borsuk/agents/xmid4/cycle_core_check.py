"""Independent finite check of the small FREECAP core reductions."""

from collections.abc import Iterable, Iterator
from fractions import Fraction as Q
from itertools import combinations, permutations, product

from check import need

Edge = tuple[int, int]
Labels = tuple[int, ...]
T = Q(9999, 10000)


def edges(n: int) -> tuple[Edge, ...]:
    return tuple(combinations(range(n), 2))


def labels(n: int, prefix: Labels = ()) -> Iterator[Labels]:
    if len(prefix) == n:
        yield prefix
    else:
        for j in range(min(4, max(prefix, default=-1) + 2)):
            yield from labels(n, (*prefix, j))


def bit_model(n: int) -> tuple[tuple[int, int], ...]:
    """For each cap, masks of edges with both/neither endpoint in it."""
    m = tuple((1 << i) | (1 << j) for i, j in edges(n))
    return tuple((sum(1 << k for k, b in enumerate(m) if c & b == b),
                  sum(1 << k for k, b in enumerate(m) if c & b == 0))
                 for c in range(1 << n))


def subset(required: int, available: int) -> bool:
    return required & available == required


def mask(es: Iterable[Edge], index: dict[Edge, int], p: Labels) -> int:
    return sum(index[min(p[i], p[j]), max(p[i], p[j])] for i, j in es)


def five() -> tuple[int, int]:
    count = failures = 0
    for n in range(1, 6):
        e = edges(n)
        idx = {edge: 1 << i for i, edge in enumerate(e)}
        k4 = tuple(mask(edges(4), idx, q) for q in combinations(range(n), 4))
        colours = {sum(idx[i, j] for i, j in e if q[i] == q[j]) for q in labels(n)}
        triangles = tuple(mask(edges(3), idx, q) for q in combinations(range(n), 3))
        cycles = tuple({mask(((0,1),(1,2),(2,3),(3,4),(0,4)), idx, q)
                        for q in permutations(range(n), 5)})
        fan = ((0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4))
        fan_specs = tuple({(mask(fan, idx, q),
                            mask(((0,1),(0,4),(2,3)), idx, q))
                           for q in permutations(range(n), 5)})
        model = bit_model(n)
        for g in range(1 << len(e)):
            if any(subset(k, g) for k in k4):
                continue
            caps = tuple(outside for inside, outside in model if inside & g == 0)
            fans = tuple(h for required, h in fan_specs if subset(required, g))
            for colour in colours:
                h = g & colour
                bad = all(outside & h for outside in caps)
                motif = any(subset(k, h) for k in (*triangles, *cycles, *fans))
                need(bad == motif, 'five-vertex classification mismatch')
                count += 1
                failures += bad
    return count, failures


RUNGS = ((0, 1), (2, 3), (4, 5))
TEMPLATES: dict[str, tuple[Edge, ...]] = {
    'separate guards': ((0,2),(0,3),(1,4),(1,5)),
    'shared guard': ((0,2),(0,3),(2,4),(3,4),(1,5)),
    'diamond-ear': ((0,2),(0,3),(1,2),(1,4),(3,5)),
    'prism': ((0,2),(2,4),(0,4),(1,3),(3,5),(1,5)),
}


def three_rungs() -> tuple[int, int, dict[str, int]]:
    e = edges(6)
    idx = {edge: 1 << i for i, edge in enumerate(e)}
    h = mask(RUNGS, idx, tuple(range(6)))
    cross = tuple(idx[edge] for edge in e if edge not in RUNGS)
    k4 = tuple(mask(edges(4), idx, q) for q in combinations(range(6), 4))
    sym = tuple(q for q in permutations(range(6)) if mask(RUNGS, idx, q) == h)
    models = tuple(
        inside for inside, outside in bit_model(6) if (inside | outside) & h == 0
    )
    motif = {name: {mask(es, idx, q) for q in sym} for name, es in TEMPLATES.items()}
    count = failures = 0
    births = dict.fromkeys(motif, 0)
    for bits in product((False, True), repeat=len(cross)):
        g = h | sum(ei for ei, take in zip(cross, bits, strict=True) if take)
        if any(subset(k, g) for k in k4):
            continue
        bad = all(inside & g for inside in models)
        hit = tuple(name for name, ms in motif.items() if any(subset(k, g) for k in ms))
        need(bad == bool(hit), 'three-rung classification mismatch')
        count += 1
        failures += bad
        for name in hit:
            births[name] += 1
    for name, es in TEMPLATES.items():
        m = mask(es, idx, tuple(range(6)))
        for edge in es:
            remove = h | (m ^ idx[edge])
            works = any(inside & remove == 0 for inside in models)
            need(works, f'redundant {name} edge')
    return count, failures, births


def radius() -> None:
    r0, r1 = Q(17, 50), Q(71, 200)
    need(16 * r1 < 6 * T*T, 'K4 excluded on entire band')
    for r, d in ((r0, Q(12, 25)), (r1, Q(4, 5))):
        bound = T*T * (3*r - T*T) / (r - T*T/4)
        need(0 < bound < d*d, 'common neighbour diameter bounds')


if __name__ == '__main__':
    radius()
    print('≤5 vertices:', five(), '(graphs/label partitions, unsat)')
    print('three rungs:', three_rungs(), '(graphs, unsat, motif counts)')
