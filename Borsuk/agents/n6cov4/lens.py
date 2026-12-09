#!/usr/bin/env python3
"""Exact checks for the outside-prototype eight-roll circle/lens fixture."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt

type Vec = tuple[Q, Q, Q]


def vec(x: int, y: int, z: int, den: int = 1) -> Vec:
    return Q(x, den), Q(y, den), Q(z, den)


H = (vec(1, 1, 1), vec(1, -1, -1), vec(-1, 1, -1), vec(-1, -1, 1))
ALPHA, HEIGHT, TILT, GAMMA = Q(3, 100), Q(201, 1000), Q(1, 7), Q(13, 100)
R2, CUT = Q(3, 8), Q(5, 32)
U0, SHIFT = vec(7, -7, 0, 20), vec(9, 9, -18, 500)


def add(a: Vec, b: Vec) -> Vec:
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def scale(c: Q, a: Vec) -> Vec:
    return c * a[0], c * a[1], c * a[2]


def sub(a: Vec, b: Vec) -> Vec:
    return add(a, scale(Q(-1), b))


def dot(a: Vec, b: Vec) -> Q:
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def cross(a: Vec, b: Vec) -> Vec:
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def norm2(a: Vec) -> Q:
    return dot(a, a)


def roll(x: Vec, axis: Vec) -> Vec:
    den = 400 + norm2(axis)
    numer = add(scale(400 - norm2(axis), x), scale(2 * dot(axis, x), axis))
    return scale(1 / den, add(numer, scale(Q(40), cross(axis, x))))


def orbit(a: Vec) -> tuple[Vec, ...]:
    return tuple(sorted({(a[i], a[j], a[k]) for i, j, k in permutations(range(3))}))


def require(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(message)


def roots(r: Q) -> tuple[Q, Q]:
    den = 10**6
    m = isqrt(r.numerator * den**2 // r.denominator)
    lo, hi = Q(m, den), Q(m + 1, den)
    require(lo**2 <= r <= hi**2, "radical enclosure")
    return lo, hi


def normals(frame: tuple[Vec, ...], label: int) -> tuple[Vec, ...]:
    return tuple(sub(frame[label], h) for i, h in enumerate(frame) if i != label)


def clique_colourable(lists: tuple[tuple[int, ...], ...]) -> bool:
    return any(len(set(colours)) == len(lists) for colours in product(*lists))


def core(lists: tuple[tuple[int, ...], ...]) -> None:
    require(not clique_colourable(lists), "core has a recolouring")
    for i in range(len(lists)):
        require(clique_colourable(lists[:i] + lists[i + 1 :]), "core not minimal")


def check(mutate: bool) -> None:
    shift = vec(0, 0, 0) if mutate else SHIFT
    centre2 = 3 * (ALPHA**2 + HEIGHT**2)
    turn2 = norm2(U0)
    trans2, axial2 = 3 * HEIGHT**2 + turn2, 3 * ALPHA**2 + TILT**2 * turn2
    r_circle = centre2 + Q(1, 4)
    require(dot(U0, H[0]) == 0 and (1 + TILT**2) * turn2 == Q(1, 4), "circle radius")
    require(trans2 + axial2 == r_circle < R2 and trans2 > CUT**2, "circle norm/height")
    require(Q(8, 3) * TILT**2 * turn2 < (4 * ALPHA) ** 2, "circle nearest")
    require(r_circle + R2 + 5 * ALPHA / Q(7, 5) < 1, "circle contact bound")
    require(dot(shift, H[0]) == 0, "lender tangential shift")
    lift2 = (1 + 1 / TILT**2) * norm2(shift)
    rad = (Q(3, 4) - 3 * (GAMMA - ALPHA) ** 2 - lift2) / 3
    root_lo, root_hi = roots(rad)
    zlo, zhi = HEIGHT - root_hi, HEIGHT - root_lo
    r_hub = 3 * (GAMMA**2 + zlo**2) + lift2
    require(zhi < 0 and r_hub < R2 - Q(1, 40), "lender norm/deficit")
    require(3 * zhi**2 > CUT**2 and 4 * lift2 < 1, "lender height/diameter")
    hubs = orbit(shift)
    for v in hubs:
        w = sub(scale(GAMMA, H[0]), scale(1 / TILT, v))
        require(all(dot(n, w) > 0 for n in normals(H, 0)), "lender nearest")
        worst = max(Q(0), *(-dot(h, w) for h in H))
        require(r_hub + R2 + worst / Q(7, 5) < 1, "lender contact bound")
        require(
            add(scale(TILT, sub(w, scale(ALPHA, H[0]))), v) == scale(TILT * (GAMMA - ALPHA), H[0]),
            "lender not orthogonal",
        )
    require(3 * ((GAMMA - ALPHA) ** 2 + rad) + lift2 == Q(3, 4), "lender unit radius")

    b0 = scale(HEIGHT, H[0])
    candidates = orbit(roll(U0, H[0]))
    for k, sign in product(range(4), (1, -1)):
        frame = tuple(roll(h, scale(Q(sign), H[k])) for h in H)
        dedicated = normals(frame, 0)
        require(
            any(all(dot(n, b0) > abs(dot(n, u)) for n in dedicated) for u in candidates),
            f"no strict same-cone antipodes: {k}/{sign}",
        )
        if k == 0:
            core(((0,), (0,)))
            continue
        recycled = normals(frame, k)
        require(
            any(
                all(min(dot(n, H[0]) * z for z in (zlo, zhi)) + dot(n, v) > 0 for n in recycled)
                for v in hubs
            ),
            f"no strict actual lender: {k}/{sign}",
        )
        core(((0, 4), (0, 4), (0,)))

    require(3 * ALPHA**2 <= Q(1, 16) ** 2 and TILT <= Q(1, 7), "passive circle constants")
    require(Q(5, 64) + Q(15, 98) < Q(1, 4), "passive circle gap")
    require(Q(1, 3) ** 2 < 3 * HEIGHT**2 < turn2 and Q(5, 48) > Q(1, 12), "outside pool")
    require(
        2 * CUT**2 - Q(3, 1000) > Q(21, 100) ** 2
        and Q(3, 2) - 2 * Q(21, 100) - 4 * CUT**2 < Q(997, 1000),
        "same-ray bound",
    )

    # Common opposite-axis escape, even for admissible unions of these modules.
    require((1 - TILT**2) / (1 + TILT**2) == Q(24, 25), "common-direction cos")
    cap2, a2 = Q(3, 400), 3 * HEIGHT**2
    require(cap2 / a2 < Q(1, 16), "centre cap")
    require(
        a2 - cap2 > Q(337, 1000) ** 2 and turn2 * cap2 / a2 < Q(124, 1000) ** 2,
        "circle projection bound",
    )
    require(Q(337 - 124, 1000) > Q(21, 100), "positive circle layer")
    require(4 * axial2 + 3 * (trans2 - Q(21, 100) ** 2) < Q(499, 500), "dedicated margin")
    require(
        3 * zhi**2 > Q(2, 5) ** 2 and 3 * zlo**2 < Q(9, 20) ** 2 and norm2(shift) < Q(1, 20) ** 2,
        "hub cap",
    )
    require(Q(2, 5) * Q(19, 20) - Q(1, 80) > Q(13, 80), "strict recycled cap")
    require(
        4 * (3 * GAMMA**2 + norm2(shift) / TILT**2) + Q(41, 140) ** 2 < Q(499, 500), "hub margin"
    )
    print("exact: 2 direct + 6 actual-loan roll failures; common opposite-axis escape")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="remove the lender's sideways shift")
    check(parser.parse_args().mutate)


if __name__ == "__main__":
    main()
