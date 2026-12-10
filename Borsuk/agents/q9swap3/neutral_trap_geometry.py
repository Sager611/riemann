"""Exact neutral traps that join a target layer to the opposite reserve borrower."""

from fractions import Fraction as Q

from chain_check import (
    Box,
    I,
    add,
    d2,
    dot,
    label,
    rational,
    reflect,
    require,
    scale,
    sub,
)
from extension_check import mix

DEN = 10**9
SEED = (-78906868, 183225442, 178889120, 292202014, -78906868, 290202014, 292202014)


def point(p: Box, q: Box) -> Box:
    """Intersect the two spheres on an affine line in the equal-distance hyperplane."""
    mu = rational(tuple(Q(x, DEN) for x in (DEN - sum(SEED), *SEED, 0)))
    normal = sub(q, p)
    two = I.p(2)
    height = two * normal[8]
    require(height.lo > 0 or height.hi < 0, "parallel contact heights")
    sign_h = I.p(1 if height.lo > 0 else -1)
    pos_h = sign_h * height
    s = sign_h * (dot(q, q) - dot(p, p) - two * dot(mu, normal)) / pos_h
    flat = (*mu[:8], s)
    offset = sub(flat, p)
    for i, j in ((0, 1), (1, 2), (2, 3), (0, 5)):
        d = rational(tuple(Q((k == i) - (k == j)) for k in range(9)))
        step = (*d[:8], -two * sign_h * dot(d, normal) / pos_h)
        a, b, c = dot(step, step), two * dot(step, offset), dot(offset, offset) - I.p(1)
        sign = 1 if b.lo > Q(1, 100) else -1 if b.hi < -Q(1, 100) else 0
        if sign:
            sigma = I.p(sign)
            root = -two * sigma * c / (sigma * b + (b.square() - I.p(4) * a * c).sqrt())
            require(-Q(1, 10**6) < root.lo <= root.hi < Q(1, 10**6), "seed is not near the root")
            y = add(flat, scale(step, root))
            require(all((z := d2(y, v)).lo <= 1 <= z.hi and z.hi - z.lo < Q(1, 10**14) for v in (p, q)),
                    "two unit equations changed")
            return y
    raise ValueError("could not find nonstationary direction in the contact hyperplane")


def traps(pts: list[Box]) -> tuple[Box, Box, Box, Box]:
    """Contract the double contact, then split the exact 4/7 tie strictly."""
    y = point(pts[9], pts[30])
    origin = rational((Q(1, 8),) * 8 + (Q(0),))
    shift = rational(tuple(Q((k == 4) - (k == 7), 10**10) for k in range(9)))
    left = add(mix(y, origin, Q(1, DEN)), shift)
    sister = tuple(left[i] for i in (0, 1, 2, 3, 5, 4, 7, 6, 8))
    quartet = left, sister, reflect(left), reflect(sister)
    require(tuple(label(z) for z in quartet) == (4, 5, 6, 7), "failed strict trap hue")
    return quartet
