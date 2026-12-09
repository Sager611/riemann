"""All-phase certificate for one instance of the split-ring borrowing obstruction."""
from fractions import Fraction
from math import lcm

from barrier import CONTACTS, axial
from repair import (
    Direction,
    Point,
    T,
    arc_mask,
    geometry,
    phase_slots,
    quarter,
    require,
    rot,
    sat,
    scale,
    sign,
    sqdist,
    sub,
)


def ring_point(i: int, k: int, u: tuple[Fraction, Fraction]) -> Point:
    a, e, b = Fraction(29, 50), Fraction(1, 1000), Fraction(203, 500)
    bu, bv = b*u[0], b*u[1]
    den = lcm(6*a.denominator, 6*e.denominator, bu.denominator, bv.denominator)
    si, sk = a.numerator*(den//(6*a.denominator)), e.numerator*(den//(6*e.denominator))
    xy = tuple(sub(scale(CONTACTS[k].v[j], sk), scale(CONTACTS[i].v[j], si)) for j in range(2))
    return Point(den, (*xy, (bu.numerator*(den//bu.denominator), 0), (bv.numerator*(den//bv.denominator), 0)))


def directions(n: int) -> list[tuple[Fraction, Fraction]]:
    # Rational quarter net; exclude its right endpoint before rotating.
    base = [((1-s*s)/(1+s*s), 2*s/(1+s*s)) for s in (Fraction(j, n) for j in range(n))]
    return [uv for x, y in base for uv in ((x, y), (-y, x), (-x, -y), (y, -x))]


def covers(ends: list[tuple[Direction, Direction]]) -> int:
    rays = {d for pair in ends for u in pair for d in (u, rot(u, -1))}
    events, idx = phase_slots(rays)
    m = len(events)
    require(m > 0, 'no blocking arcs')
    chambers = boundaries = 0
    for a, b in ends:
        ia, ib = idx[a], idx[b]
        mask = arc_mask(idx[rot(a, -1)], ia, m) & arc_mask(idx[rot(b, -1)], ib, m)
        chambers |= mask
        boundaries |= mask & ~(1 << ia) & ~(1 << ib)
    require(chambers == boundaries == (1 << m)-1, 'an angular chamber or boundary escaped')
    return m


def main() -> None:
    pts = list(CONTACTS)
    groups: dict[tuple[int, int], list[int]] = {}
    for i in range(3):
        for k in range(3):
            if i == k:
                continue
            groups[i, k] = []
            for u in directions(8):
                groups[i, k].append(len(pts))
                pts.append(ring_point(i, k, u))
    start = len(pts)
    s = Fraction(1, 100)
    h, height = (1-s*s)/(1+s*s), 2*s/(1+s*s)
    pts.extend(axial(p, (Fraction(1), -h), height) for p in CONTACTS)
    g = geometry(pts, T)
    require(g.deep == set(range(start, start+3)), 'wrong deep set')
    require(set(g.unit) == {(0, 1), (0, 2), (1, 2), *((i, start+i) for i in range(3))}, 'extra unit edge')
    far = set(g.far)
    for (i, k), members in groups.items():
        for v in members:
            require((i, v) in far, 'ring point not far from its owner')
            a, da = sqdist(pts[v], pts[k])
            require(sign(sub(scale(a, 4), (da, 0))) > 0, 'within 1/2 of a contact')
            for j in range(3):
                if j != k:
                    b, db = sqdist(pts[v], pts[j])
                    require(sign(sub(scale(b, da), scale(a, db))) > 0, 'wrong nearest contact or tie')
    event_counts: list[int] = []
    for p, q, r in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        witnesses = [(i, j) for i in groups[p, r] for j in groups[q, r] if tuple(sorted((i, j))) in far]
        event_counts.extend(covers([(pts[i].b(), rot(pts[j].b(), -h)) for i, j in witnesses]) for h in (1, 2, 3))
    # Redundant representative SAT replay. Arc proof above grants closed ties at every phase.
    fixed = {0: 0, 1: 1, 2: 4}
    palettes = {i: {quarter(pts[i].b()), 4, fixed[k]} for (_, k), indices in groups.items() for i in indices}
    require(sat(len(pts), g.far, fixed, palettes) is None, 'representative frame unexpectedly SAT')
    print(f'{len(pts)} points; {len(g.far)} T-edges; {len(g.deep)} deep. All 9 open-chamber + boundary covers: {event_counts}.')
    print('Unlimited nearest borrowing, one contact reserved: all frames blocked; representative UNSAT/DRAT verified.')
    fixed = {0: 0, 1: 1, 2: 2}
    palettes = {}
    for (_, k), indices in groups.items():
        for i in indices:
            ray = pts[i].b()
            c = quarter(ray)
            miss = {(c-1) % 4} if any(sign(z) == 0 for z in ray) else set()
            palettes[i] = {c, 4, fixed[k]} | miss
    result = sat(len(pts), g.far, fixed, palettes)
    print('Neutral reserve at aligned closed frame:', 'UNSAT/DRAT' if result is None else 'SAT (verified)')


if __name__ == '__main__':
    main()
