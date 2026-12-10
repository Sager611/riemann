"""Outward dyadic tests for the alternating hexagons and the lower turn."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, permutations, product
from sys import stdout

from chain_check import T2, TWO, I, L, O, Q, S, Z, _sin

R = Q(557, 1000)
B = Q(251, 1000)
H = (O + T2) / TWO
ROOT3 = Q(3).sqrt()
type V2 = tuple[I, I]
type Edge = tuple[int, int]
type Point = tuple[V2, V2]
ZERO = (Z, Z)


def require(*, ok: bool, label: str) -> None:
    """Reject failed exact comparisons, including under -O."""
    if not ok:
        raise ValueError(label)


def scale(v: V2, k: I) -> V2:
    """Multiply a vector by a scalar."""
    return k * v[0], k * v[1]


def rot(v: V2, w: V2) -> V2:
    """Rotate by the unit vector w in complex notation."""
    return v[0] * w[0] - v[1] * w[1], v[1] * w[0] + v[0] * w[1]


def dot(v: V2, w: V2) -> I:
    """Outward dot product."""
    return v[0] * w[0] + v[1] * w[1]


def dist2(x: Point, y: Point) -> I:
    """Squared Euclidean distance."""
    (a, b), (c, d) = x
    (u, v), (w, z) = y
    return (a-u).sq() + (b-v).sq() + (c-w).sq() + (d-z).sq()


def geometry(
    points: tuple[Point, ...],
    contacts: tuple[V2, V2, V2],
    owners: tuple[int, ...],
    far: set[Edge],
    *,
    saturated: bool,
) -> None:
    """Check every distance except the analytic unit contact equalities."""
    r = R.sq()
    require(
        ok=Q(773, 2500).hi < r.lo <= r.hi < Q(226000, 679999).lo,
        label="radius band",
    )
    for i, (w, p) in enumerate(points):
        require(ok=L.sq().hi < dot(p, p).lo, label=f"depth {i}")
        norm = dot(w, w) + dot(p, p)
        rad_ok = norm.lo <= r.lo <= r.hi <= norm.hi if saturated else norm.hi < r.lo
        require(ok=rad_ok, label=f"norm {i}")
        scores = tuple(dot(w, c) for c in contacts)
        owner = scores[owners[i]].lo
        require(
            ok=all(owner > s.hi for j, s in enumerate(scores) if j != owners[i]),
            label=f"owner {i}",
        )
        for j, contact in enumerate(contacts):
            d = dist2(points[i], (contact, ZERO))
            require(ok=d.hi < T2.lo, label=f"actual list {i}/{j}")
    for a, b in combinations(range(len(points)), 2):
        d = dist2(points[a], points[b])
        require(ok=0 < d.lo <= d.hi < S, label=f"distinct and unit cap {a}/{b}")
        far_ok = d.lo > T2.hi if (a, b) in far else d.hi < T2.lo
        require(ok=far_ok, label=f"threshold {a}/{b}")
    for i, j in ((0, 2), (1, 2)):
        d = dist2((contacts[i], ZERO), (contacts[j], ZERO))
        require(ok=d.lo <= S <= d.hi, label="unit-contact identity")
    d = dist2((contacts[0], ZERO), (contacts[1], ZERO))
    require(ok=d.hi < T2.lo, label="remaining contact edge")


def hexagons(*, mutate: bool) -> None:
    """Two W profiles per owner; edges at 120° and 180° only."""
    level = O / (TWO * R) - R
    u = (R.sq() - level.sq()).sqrt()
    p = (H / Q(4) - B.sq()).sqrt()
    y, h = Q(11, 200), B / TWO
    step = Q(1, 2), ROOT3 / TWO
    roots = [(O, Z)]
    for _ in range(5):
        roots.append(rot(roots[-1], step))
    points: list[Point] = []
    for side in (1, -1):
        for idx, root in enumerate(roots):
            points.append(((Q(side) * p, y + Q(side * (-1)**idx) * h), scale(root, B)))
    far = {(i, j + 6) for i in range(6) for j in range(6) if (j-i) % 6 in (2, 3, 4)}
    if mutate:
        far.remove((0, 3 + 6))
    geometry(tuple(points), ((u, level), (Z-u, level), (Z, Z-R)), (0,)*6 + (1,)*6, far,
             saturated=False)
    good = 0
    for a, b in product(range(2), repeat=2):
        for labels_a in permutations((0, 3, 4)):
            for labels_b in permutations((1, 3, 4)):
                labels = tuple(labels_a[((i-a) % 6)//2] for i in range(6)) + tuple(
                    labels_b[((i-b) % 6)//2] for i in range(6))
                good += all(labels[i] != labels[j] for i, j in far)
    expected = 12
    require(ok=good == expected, label="hexagon phase count")
    stdout.write(f"hex: {len(far)} far edges, full actual lists, measure {good}/144\n")


def lower_turn() -> None:
    """Two 90° far matches and a 150° far cross, all strict."""
    r = R.sq()
    c = (O / (TWO * R) - R) / R
    step = c, _sin(c)
    b_contact = rot(step, step)
    contacts = (R, Z), scale(b_contact, R), scale(step, Z-R)
    a = (r - B.sq()).sqrt()
    d = (H-TWO*r)/(TWO*a.sq())
    e = (H-TWO*r-ROOT3*B.sq())/(TWO*a.sq())
    q = Q(7, 80)
    t = (O-q.sq())/(O+q.sq()), (Z-TWO*q)/(O+q.sq())
    v1, v2 = rot(t, (Z-d, _sin(d))), rot(t, (Z-e, _sin(e)))
    t2 = rot(v2, (Z-d, Z-_sin(d)))
    rays = (O, Z), (Z-Q(1, 2), ROOT3/TWO), (Z, O), (Z-ROOT3/TWO, Z-Q(1, 2))
    pairs = zip((t, t2, v1, v2), rays, strict=True)
    points = tuple((scale(w, a), scale(p, B)) for w, p in pairs)
    geometry(points, contacts, (0, 0, 1, 1), {(0, 2), (1, 3), (0, 3)}, saturated=True)
    stdout.write("turn: 90/90/150 far, nonfar remaining cross, full actual lists\n")


def capacity(*, mutate: bool) -> None:
    """Check the rational angular capacity constants (degrees)."""
    rho = Fraction(1, 9100 if mutate else 10000)
    loss = 8 * ((1 + 2 * rho) ** 2 - Fraction(999, 1000) ** 2)
    lam = h = Fraction(1, 100)
    two_slots = 240
    for d_max, gamma, k in ((Fraction(2, 25), Fraction(8, 5), 44),
                            (Fraction(1, 25), Fraction(3, 2), 49)):
        m = d_max + 2 * h
        width = gamma + max(m, lam)
        trig_floor = Fraction(4, 5) * (gamma - m) / 60
        require(ok=trig_floor > loss, label="cosine loss budget")
        require(ok=3 * k * (width + lam + m) < two_slots, label="slot capacity")
    require(ok=Fraction(1, 25) > lam + 2 * h, label="orientation margin")
    stdout.write("directed capacity constants verified\n")


def main() -> None:
    """Replay the controls and targeted rejection mutations."""
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mutate", action="store_true")
    mode.add_argument("--mutate-capacity", action="store_true")
    args = parser.parse_args()
    capacity(mutate=args.mutate_capacity)
    hexagons(mutate=args.mutate)
    lower_turn()


if __name__ == "__main__":
    main()
