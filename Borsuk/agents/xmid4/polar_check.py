"""Exact repairs and unit-edge blocker for POLAR-FREECAP."""

from fractions import Fraction as Q
from itertools import combinations, product

from check import Vec, active_rule, canonical, dot, need, reflect, tetra
from interval_check import (
    HI,
    LO,
    POLE,
    POW_MID,
    POW_U,
    SLIDES,
    T4,
    geometry,
    pow_scores,
    sqdist,
    sqrt_bracket,
    unit_chord,
)

R0, R1 = Q(69, 200), Q(173, 500)
T = Q(9999, 10000)
CHARTS = ((-11485, -6687), (16198, -6926), (-839, 9547), (652, 550))
ROWS = ((-3936, 2193, -2388, -2850), (-634, 1011, 2693, -5045),
        (2281, -3299, 2040), (8148, -4694, 4216), (2343, 3139, -3030))
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2))
Edge = tuple[int, int]


def row(v: tuple[int, ...]) -> Vec:
    return tuple(Q(a, 10000) for a in v)


def sphere(v: Vec) -> Vec:
    q = dot(v, v)
    return (*(2 * a / (1 + q) for a in v), (1 - q) / (1 + q))


def add(v: Vec, w: Vec) -> Vec:
    return tuple(a + b for a, b in zip(v, w, strict=True))


def payload() -> tuple[Vec, ...]:
    a, pole, tail, chart, chart_normal = map(row, ROWS)
    u = sphere(chart)
    normal = add((Q(1), Q(0), Q(0), Q(0)), tuple(-b for b in u))
    e = reflect((Q(0), Q(1, 2), Q(1, 2), Q(1, 2)), (Q(0), *chart_normal))
    c = add(a, reflect(add((Q(1, 2), Q(0), Q(0), Q(0)), e), normal))
    return a, add(a, u), c, add(a, sphere(tail)), pole


def choices(pts: tuple[Vec, ...], pairs: tuple[Edge, ...], conflicts: tuple[Edge, ...],
            ceiling: Q) -> list[tuple[int, ...]]:
    # Tiny receipt only. For general sets, the same clauses form 2-SAT.
    return [tuple(i for i, x in enumerate(flags) if x)
            for flags in product((False, True), repeat=len(pts))
            if all(not c or p[3] <= ceiling for c, p in zip(flags, pts, strict=True))
            and all(not (flags[i] and flags[j]) for i, j in pairs)
            and all(flags[i] or flags[j] for i, j in conflicts)]


def repair_fixtures() -> None:
    fixed = T4 + unit_chord(POW_MID, POW_U) + (POLE,)
    cases: list[tuple[str, Q, Q, tuple[Vec, ...]]] = [('A', LO, HI, fixed)]
    for s in SLIDES:
        m, u, n, v, pole = map(row, s.data)
        name = 'c04' if s.power else 'T4'
        cases.append((f'B/{name}', s.r, s.r, unit_chord(m, u) + unit_chord(n, v) + (pole,)))
    for name, lo, hi, pts in cases:
        far = ((pts[0], pts[1]), (pts[2], pts[3]))
        _, _, _, worst = geometry(lo, hi, pts, far)
        need(worst < T*T, 'no other far edges on A/B')
        cap = tuple(min(ij, key=lambda i: pts[i][3]) for ij in ((0, 1), (2, 3)))
        need(all(pts[i][3] < 0 for i in cap), 'one strictly polar endpoint per edge')
        # All far edges go across the split; no side-score hypothesis.
        print(f'{name} [{lo},{hi}] cap indices {cap}; all other points may share one side')


def check_blocker() -> None:
    raw = tuple((*sphere(row(v)), Q(0)) for v in CHARTS)
    need(all(dot(p, p) == 1 for p in raw), 'unit contact shapes')
    q, defects = canonical(raw, 3 * R1)
    key, sites = active_rule(defects)
    need(key == 'c26' and q == raw, 'unique c26 canonical frame')
    need(min(defects) > 1 - T*T, 'contact-contact distances < T')
    weights, depths = tetra(q, 3 * R0)
    need(min(weights) > Q(21, 100), 'fat weights')
    need(min(depths) > Q(7, 50)**2, 'fat facets')
    pts = payload()
    need(len(set(pts)) == 5 and all(dot(p, p) < R0 for p in pts), 'strict interior payload')
    need(pts[-1][3] < Q(-1, 2) and max(p[3] for p in pts) < Q(1, 2), 'canonical normal forced')
    need(pts[2][3] > 0 and pts[3][3] > Q(3, 8), 'positive C and forced positive tip D')
    for i, j in combinations(range(5), 2):
        d2 = sqdist(pts[i], pts[j])
        need(d2 == 1 if (i, j) in EDGES else d2 < T*T, 'required edges and compatibility')
    ends = (sqrt_bracket(3 * R0)[0], sqrt_bracket(3 * R1)[1])
    best = (0, 3, 3, 0)
    gaps: list[Q] = []
    for rho in ends:
        for p in q:
            h = tuple(rho * v for v in p)
            need(all(sqdist(x, h) < T*T for x in pts), 'payload-contact compatibility')
        for pt, k in zip(pts[:4], best, strict=True):
            vals = pow_scores(q, sites, rho, pt)[1:]
            gaps.extend(vals[k] - s for j, s in enumerate(vals) if j != k)
    need(min(gaps) > Q(1, 250), 'strict side gaps > .004')
    conflicts = tuple((i, j) for i, j in EDGES if best[i] == best[j])
    lifted = choices(pts[:4], EDGES, conflicts, Q(1, 2))
    need(lifted == [(2, 3), (1, 3)], 'unrestricted cap must include tip D')
    need(not choices(pts[:4], EDGES, conflicts, Q(3, 8)), 'polar cap blocked')
    print(f'c26 [{R0},{R1}]: labels {tuple(k+1 for k in best)}, tip z={float(pts[3][3]):.8f}')
    print(f'side gap > .004 (min {float(min(gaps)):.6f}), weight {float(min(weights)):.6f}, '
          f'facet distance > .14 (min² {float(min(depths)):.6f})')


if __name__ == '__main__':
    repair_fixtures()
    check_blocker()
