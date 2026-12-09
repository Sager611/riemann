"""Exact nine-point obstruction and one contact-borrowing control at T=19/20."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm

from repair import (
    Point,
    T,
    check_colouring,
    ge,
    geometry,
    mul,
    quarter,
    require,
    sat,
    sqdist,
)

CONTACTS = [Point(6, ((0, 0), (0, 2), (0, 0), (0, 0))),
            Point(6, ((-3, 0), (0, -1), (0, 0), (0, 0))),
            Point(6, ((3, 0), (0, -1), (0, 0), (0, 0)))]


def axial(p: Point, w: tuple[F, F], b: F) -> Point:
    a, c = w
    d = lcm(p.den*a.denominator, p.den*c.denominator, b.denominator)
    w_num = a.numerator*(d//(p.den*a.denominator)), c.numerator*(d//(p.den*c.denominator))
    return Point(d, (mul(w_num, p.v[0]), mul(w_num, p.v[1]), (b.numerator*(d//b.denominator), 0), (0, 0)))


def main() -> None:
    t, s = F(1, 20), F(1, 100)
    a, b = (1-3*t*t)/(1+3*t*t), 2*t/(1+3*t*t)
    h, v = (1-s*s)/(1+s*s), 2*s/(1+s*s)
    pts = CONTACTS + [axial(p, (a, F(0)), b) for p in CONTACTS] + [axial(p, (F(1), -h), v) for p in CONTACTS]
    g = geometry(pts)
    require(g.deep == {6, 7, 8} and g.owner[3:] == [-1, -1, -1, 0, 1, 2], 'wrong shallow/deep sets')
    require(all(quarter(pts[i].b()) == 0 for i in (3, 4, 5)), 'not in common quarter')
    require(all((i, j) in g.far for i, j in combinations((3, 4, 5), 2)), 'no shallow far triangle')
    # Relax even Theorem R: do not pin contacts or deep points at all, move any shallow to reserve.
    palettes = {i: {0, 4} for i in (3, 4, 5)}
    require(sat(len(pts), g.far, {}, palettes) is None, 'one-spill rule survived')
    print(f'9 points, 3 deep; {len(g.far)} far edges. One spill: UNSAT, verified DRAT (all frames by relabelling).')
    # Add only the nearby contact colour to each shallow list; stay within five colours.
    fixed = {0: 0, 1: 1, 2: 4}
    for i in (3, 4, 5):
        z2, d = sqdist(pts[i], pts[i-3])
        require(not ge(z2, d, F(1, 16)), 'shallow point not in 1/4 contact neighbourhood')
        palettes[i].add(fixed[i-3])
    check_colouring([0, 1, 4, 0, 1, 4, 2, 2, 2], g.far, fixed)
    require(sat(len(pts), g.far, fixed, palettes) is not None, 'borrowing control failed')
    require(a > T, 'shallow triangle below threshold')
    print('Borrow nearest contact colour inside distance 1/4: SAT, model + explicit colouring checked.')


if __name__ == '__main__':
    main()
