"""Verify strict rule obstructions in rational Euclidean coordinates."""

from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from typing import NamedTuple

from check import (
    CAP,
    Site,
    Vec,
    active_rule,
    canonical,
    contacts,
    dot,
    need,
    sub,
    tetra,
)

LO, HI = Q(17, 50), Q(71, 200)
T4 = ((Q(1, 2), Q(0), Q(0), Q(-11, 50)), (Q(-1, 2), Q(0), Q(0), Q(-11, 50)))
POLE = (Q(0), Q(0), Q(0), Q(-51, 100))
POW_MID = (Q(1, 200), Q(-7, 1000), Q(-11, 1000), Q(-27, 125))
POW_U = (Q(1, 50), Q(-47, 50), Q(-1, 100))


class Slide(NamedTuple):
    power: bool
    r: Q
    side: int
    cutoff: Q
    data: tuple[tuple[int, ...], ...]


# Read each row as (cap midpoint, cap chart, side midpoint, side chart, pole) / 10000.
SLIDES = (
    Slide(True, HI, 3, Q(-1, 500), (
        (86, -41, -75, -2116), (272, -9423, -26), (333, 787, 1849, 1431),
        (1038, 1568, -3678), (1205, 2110, -1279, -5018))),
    Slide(True, LO, 1, Q(2, 89), (
        (742, -256, 521, -2498), (-1066, -8971, -1257), (1183, -894, -1790, 1259),
        (953, -619, 3759), (1963, -1390, 1425, -5051))),
    Slide(False, HI, 4, Q(2237, 10000), (
        (0, -20, -39, -2244), (10000, -86, -31), (-783, 1726, -785, 1380),
        (-909, -3808, -907), (-1560, -1546, -1560, -5007))),
    Slide(False, LO, 1, Q(2393, 10000), (
        (42, -409, 427, -2493), (9931, 845, -810), (886, -887, -1756, 1277),
        (947, -949, 3859), (1569, -1571, 1433, -5100))),
)


def unit_chord(mid: Vec, u: Vec) -> tuple[Vec, Vec]:
    need(len(mid) == 4 and len(u) == 3, 'chord dimensions')
    n = dot(u, u)
    d = (*(2 * a / (1 + n) for a in u), (1 - n) / (1 + n))
    return (tuple(a + b / 2 for a, b in zip(mid, d, strict=True)),
            tuple(a - b / 2 for a, b in zip(mid, d, strict=True)))


def sqrt_bracket(r: Q) -> tuple[Q, Q]:
    scale = 10**8
    t = r * scale**2 / 3
    n = isqrt(t.numerator // t.denominator)
    a, b = Q(n, scale), Q(n + 1, scale)
    need(a*a <= r/3 <= b*b, 'sqrt bracket')
    return a, b


def pow_scores(q: tuple[Vec, ...], sites: tuple[Site, ...], rho: Q, p: Vec) -> Vec:
    frame = tuple(rho * dot(p, sub(h, q[0])) for h in q[1:])
    return tuple(-dot(site[:3], frame) + site[3] * p[3] + site[4] for site in sites)


def sqdist(a: Vec, b: Vec) -> Q:
    d = sub(a, b)
    return dot(d, d)


def geometry(
    lo: Q, hi: Q, payload: tuple[Vec, ...], unit: tuple[tuple[Vec, Vec], ...],
) -> tuple[tuple[Vec, ...], tuple[Site, ...], tuple[Q, Q], Q]:
    need(0 < lo <= hi, 'ordered positive radii')
    q, s = canonical(contacts(), hi)
    key, sites = active_rule(s)
    need(key == 'c04', 'unique directional cone')
    # Defect order and weights are invariant under positive scaling.
    w, depths = tetra(q, lo)
    need(min(w) > Q(6, 25), 'fat weights')
    need(Q(19, 100)**2 < min(depths), 'facet distances > .19')
    need(max(depths)*hi/lo < Q(1, 5)**2, 'facet distances < .20')
    need(all(dot(p, p) == 3 for p in q), 'contact sphere')
    need(all(0 <= v < 1 for v in s), 'contact diameter')
    need(len(payload) == len(set(payload)), 'distinct payload')
    need(all(len(p) == 4 and dot(p, p) < lo for p in payload), 'interior payload')
    need(bool(unit) and all(a in payload and b in payload for a, b in unit), 'edges')
    need(all(sqdist(a, b) == 1 for a, b in unit), 'unit length')
    rest = [sqdist(a, b) for a, b in combinations(payload, 2) if (a, b) not in unit]
    levels = tuple(p[3] for p in payload)
    need(max(levels) < Q(1, 2) and min(levels) < -Q(1, 2), 'orientation forced')
    bracket = sqrt_bracket(lo)[0], sqrt_bracket(hi)[1]
    for rho in bracket:
        heads = tuple(tuple(rho * v for v in p) for p in q)
        rest.extend(sqdist(p, h) for p in payload for h in heads)
    worst = max(rest + [1 - v for v in s])
    need(worst < 1, 'other distances strictly below one')
    return q, sites, bracket, worst


def check_fixed() -> None:
    b = unit_chord(POW_MID, POW_U)
    q, sites, bracket, worst = geometry(LO, HI, T4 + b + (POLE,), (T4, b))
    need(all(p[3] < CAP for p in T4), 'T4 cap strictly wins')
    vals = (pow_scores(q, sites, rho, p) for rho in bracket for p in b)
    need(min(v[0] - max(v[1:]) for v in vals) > Q(3, 1000), 'power cap strictly wins')
    need(worst < Q(499, 500), 'cross distances squared < .998')
    print(f'[{LO}, {HI}]: fixed T4 and c04 obstructed; other d² < .998')


def check_slide(row: Slide) -> None:
    m, u, n, v, pole = (tuple(Q(x, 10000) for x in vec) for vec in row.data)
    a, b = unit_chord(m, u), unit_chord(n, v)
    k = row.side
    need(1 <= k <= 4, 'side index')
    q, sites, bracket, worst = geometry(row.r, row.r, a + b + (pole,), (a, b))
    for rho in bracket:
        for p in a + b:
            vals = (pow_scores(q, sites, rho, p) if row.power
                    else (Q(0), *(rho * dot(p, h) for h in q)))
            if p in a:
                gain = vals[0] - max(vals[1:]) if row.power else -p[3]
                need(gain > row.cutoff, 'strict cap lower cutoff')
            else:
                gain = vals[0] - vals[k] if row.power else -p[3]
                need(gain < row.cutoff, 'strict side upper cutoff')
                need(vals[k] > max(vals[j] for j in range(1, 5) if j != k), 'side wins')
    name = 'c04' if row.power else 'T4'
    need(worst < Q(4997, 5000), 'cross distances squared < .9994')
    print(f'{row.r}: {name} slide blocked by cap/side {k} at {row.cutoff}; d² < .9994')


def check_good() -> None:
    poles = (POLE, (Q(0), Q(0), Q(0), Q(49, 100)))
    q, sites, _, worst = geometry(LO, HI, poles, (poles,))
    need(poles[0][3] < CAP < poles[1][3], 'T4 separates pole pair')
    # Scores on the normal line do not depend on rho.
    a, b = (pow_scores(q, sites, Q(0), p) for p in poles)
    need(a[0] > max(a[1:]) and b[0] < max(b[1:]), 'c04 separates pole pair')
    need(worst < Q(39, 40)**2, 'margin on good example')
    print(f'[{LO}, {HI}]: polar-only set passes both fixed rules at T=39/40')


if __name__ == '__main__':
    check_fixed()
    for cert in SLIDES:
        check_slide(cert)
    check_good()
