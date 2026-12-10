"""Exact geometry and colour tests for the retained-hull four-borrower obstruction."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from sys import argv
from typing import TypeAlias

Pair: TypeAlias = tuple[int, int]
BASE = range(8)
RESERVE = 8
DEN = 10**9
SCALE = 10**24
T2 = Q(9999999, 10000000)
GAP = Q(9999, 10000)
B, C = Q(35, 74), Q(12, 37)
J = (0, 2, 1, 3, 6, 7, 4, 5)
CHAINS = (28, 29, 30, 31)
TARGETS = (9, 9, 20, 20)
LABELS = (0, 1, 0, 2)

FLOOR = Q(511, 512)  # minimum inherited explicit squared eligibility bound
SITE_SEP = Q(1, 5)
UNIT_GAP = Q(996, 1000)

# Each row omits mu_7, which is the mass remainder. The height is not fitted data.
ROWS = (
    (0, 1, (-91743242, 305741311, 304741311, -91743242, 304741311, 304741311, -18239379)),
    (0, 2, (-91848195, 304929788, 305929788, -90848195, 304929788, 304929788, -19011381)),
    (0, 3, (-103970189, 4141928, -129769332, 279140087, 278140087, 278140087, 197088682)),
    (0, 4, (-63243811, 48848168, 15970311, -63243811, 367771355, 366771355, 163563216)),
    (0, 5, (-63243810, 48848164, 15970310, -63243810, 366771356, 367771356, 163563219)),
    (0, 6, (-50477596, 39985993, 6456661, -50477596, 359186403, 359186403, 360186403)),
    (0, 7, (-50477596, 39985993, 6456661, -50477596, 359186403, 359186403, -24046673)),
    (1, 0, (437405440, -123959406, -123959406, 185621306, 436405440, 436405440, -123959406)),
    (1, 2, (255830636, -117260968, 256830636, 255830636, 255830636, 255830636, -81446121)),
    (1, 3, (333233802, -162499341, 153562815, 334233802, 333233802, 333233802, -162499341)),
    (1, 4, (278691100, -118580668, -118580668, 195808410, 500411582, 499411582, -118580668)),
    (1, 5, (278691280, -118580680, -118580680, 195808402, 499411520, 500411520, -118580680)),
    (1, 6, (351151623, -113166629, -113166629, -66106606, 351151623, 351151623, 352151623)),
    (1, 7, (351151623, -113166629, -113166629, -66106606, 351151623, 351151623, -113166629)),
)


def require(test: bool, message: str) -> None:
    """Fail on any ambiguous inequality, even under -O."""
    if not test:
        raise ValueError(message)


@dataclass(frozen=True)
class Interval:
    """Closed rational enclosure."""

    lo: Q
    hi: Q

    @staticmethod
    def p(value: int | Q) -> I:
        """Exact rational constant."""
        return I(Q(value), Q(value))

    def __add__(self, other: I) -> I:
        return I(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: I) -> I:
        return I(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> I:
        return I(-self.hi, -self.lo)

    def __mul__(self, other: I) -> I:
        pts = tuple(x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi))
        return I(min(pts), max(pts))

    def __truediv__(self, other: I) -> I:
        require(other.lo > 0, "denominator not strictly positive")
        return self * I(1 / other.hi, 1 / other.lo)

    def sqrt(self) -> I:
        """Rational enclosure by integer square roots, failing closed."""
        require(self.lo > 0, "radicand not strictly positive")
        lo = isqrt(self.lo.numerator * SCALE**2 // self.lo.denominator)
        hi = isqrt(self.hi.numerator * SCALE**2 // self.hi.denominator) + 1
        return I(Q(lo, SCALE), Q(hi, SCALE))

    def square(self) -> I:
        """Tight square enclosure."""
        lo = Q(0) if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return I(lo, max(self.lo**2, self.hi**2))


I: TypeAlias = Interval  # noqa: E741 — interval notation
Box: TypeAlias = tuple[I, ...]
Rats: TypeAlias = tuple[Q, ...]
H = I.p(Q(3, 4) * (1 - C**2) - C / 2).sqrt() - I.p(B)


def rational(values: Rats) -> Box:
    """Enclose rational coordinates exactly."""
    return tuple(I.p(v) for v in values)


def add(a: Box, b: Box) -> Box:
    """Coordinate sum."""
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a: Box, b: Box) -> Box:
    """Coordinate difference."""
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(a: Box, k: I) -> Box:
    """Scale the vector."""
    return tuple(x * k for x in a)


def dot(a: Box, b: Box) -> I:
    """Inner product in simplex coordinates."""
    return sum((x * y * I.p(1 if i == 8 else Q(1, 2)) for i, (x, y) in enumerate(zip(a, b, strict=True))), I.p(0))


def d2(a: Box, b: Box) -> I:
    """Squared distance in simplex coordinates."""
    return sum((x.square() * I.p(1 if i == 8 else Q(1, 2)) for i, x in enumerate(sub(a, b))), I.p(0))


def reflect(p: Box) -> Box:
    """Swap 1/2 and neutral blocks 45/67, reflect height."""
    return (*(p[j] for j in J), -p[8])


def anchor(j: int) -> Box:
    """Pinned simplex vertex."""
    return tuple(I.p(i == j) for i in range(9))


def support(p: Box) -> frozenset[int]:
    """Exact maximum labels for rational old barycentrics."""
    require(all(v.lo == v.hi for v in p[:8]), "expected rational old barycentrics")
    return frozenset(j for j in BASE if p[j].lo == max(v.lo for v in p[:8]))


def label(p: Box) -> int:
    """Verified strict label of a fresh point."""
    i = max(BASE, key=lambda j: p[j].lo)
    require(all(j == i or p[j].hi < p[i].lo for j in BASE), "non-strict fresh label")
    return i


def sites() -> list[Box]:
    """Original 28 sites in inherited gate_hull.py order."""
    out = [anchor(i) for i in BASE]
    for sign, groups in ((1, ((0, 1), (2, 3))), (-1, ((0, 2), (1, 3)))):
        for low in groups:
            out.append((*(I.p(Q(1, 8) + C * (Q(1, 4) - (j in low))) for j in BASE), I.p(-sign * B)))
            out.extend(
                (*(I.p(Q(3 if j in low + neutral else -1, 8)) for j in BASE), H * I.p(sign))
                for neutral in ((4, 5), (6, 7), (4, 6), (5, 7))
            )
    return out


def odd(w: Q, r: Q) -> Box:
    """Unit-diameter antipodal half-vector; J acts by minus one."""
    t = I.p(Q(1, 4) - w**2 - 2 * r**2).sqrt()
    return (*rational((Q(0), -w, w, Q(0), -r, -r, r, r)), -t)


def seed(p: int, v: int, q: int) -> Box:
    """J-even rational point of barycentric mass 1."""
    a, b, c = (Q(x, DEN) for x in (p, v, q))
    m = (1 - a - 2 * b - c) / 4
    return rational((a, b, b, c, m, m, m, m, Q(0)))


def borrowers(layer: Box) -> tuple[Box, Box, Box, Box]:
    """Set odd norm 1/2, then solve the two even shells and their separation."""
    A = scale(add(layer, reflect(layer)), I.p(Q(1, 2)))
    D = sub(layer, A)
    b0 = odd(Q(160623263, DEN), Q(247672812, DEN))
    b1 = odd(Q(-212923976, DEN), Q(257934569, DEN))
    k0, k1 = I.p(1) - d2(b0, D), I.p(1) - d2(b1, D)
    g = (k0 + k1 - d2(b0, b1)) * I.p(Q(1, 2))
    u = sub(seed(335738504, 120924661, 74149402), A)
    v = sub(seed(-134883514, 168922852, 305388770), A)
    uu = dot(u, u)
    z = sub(v, scale(u, dot(v, u) / uu))
    x0 = add(A, add(scale(u, (k0 / uu).sqrt()), b0))
    x1 = add(A, add(add(scale(u, g / (k0 * uu).sqrt()), scale(z, ((k1 - g.square() / k0) / dot(z, z)).sqrt())), b1))
    return x0, x1, reflect(x0), reflect(x1)


def blocker(target: Box, seed7: tuple[int, ...]) -> Box:
    """Unit contact fixed by its rational barycentrics and positive height change."""
    require(len(seed7) == 7, "expected seven coordinates")
    mu = tuple(Q(a, DEN) for a in (*seed7, DEN - sum(seed7)))
    plan = (*rational(mu), target[8])
    radius = (I.p(1) - d2(plan, target)).sqrt()
    return (*plan[:8], target[8] + radius)


def old_unit(points: list[Box], i: int, j: int) -> bool:
    """The inherited exact old-site unit identities, indexed by role."""
    if i in BASE:
        return j in BASE
    k, r = divmod(i - RESERVE, 5)
    m, s = divmod(j - RESERVE, 5)
    same_wing = k // 2 == m // 2
    if r == s == 0:
        return not same_wing
    if r and s:
        return same_wing and not support(points[i]) & support(points[j])
    return k == m


def far_edges(points: list[Box], unit_new: set[Pair]) -> set[Pair]:
    """Classify all pairs; inherited and analytic exact equalities also enclose 1."""
    edges: set[Pair] = set()
    for (i, a), (j, b) in combinations(enumerate(points), 2):
        d = d2(a, b)
        require(d.lo > 0, f"overlap {i} {j}")
        if (i, j) in unit_new or (j < 28 and old_unit(points, i, j)):
            require(d.lo <= 1 <= d.hi and d.hi - d.lo < Q(1, 10**15), f"unit check {i} {j}: {float(d.lo):.9f}")
            edges.add((i, j))
        else:
            require(d.hi < GAP, f"gap check {i} {j}: {float(d.hi):.9f}")
    return edges


def fixture(*, mutate: bool) -> tuple[list[Box], list[int], set[Pair], dict[Pair, int]]:
    """Assemble exact set and all intended contacts, not relying on numerical output."""
    orig = sites()
    new = borrowers(orig[9])
    require(tuple(label(x) for x in new) == LABELS, "wrong borrower label")
    points = orig + list(new)
    colours = [min(support(p)) for p in orig] + list(LABELS)
    units = set(zip(TARGETS, CHAINS, strict=True)) | {(i, j) for i in CHAINS[:2] for j in CHAINS[2:]}
    blockers: dict[Pair, int] = {}
    for i, j, row in ROWS:
        if mutate and (i, j) == (0, 3):
            continue
        pt = blocker(new[i], row)
        for who, hue, r in ((i, j, pt), (i + 2, J[j], reflect(pt))):
            require(label(r) == hue and (who, hue) not in blockers, "bad deletion provenance")
            blockers[who, hue] = len(points)
            units.add((CHAINS[who], len(points)))
            points.append(r)
            colours.append(hue)
    edges = far_edges(points, units)
    require(all(-Q(1, 2) < p[8].lo <= p[8].hi < Q(1, 2) for p in points), "bad eligible heights")
    return points, colours, edges, blockers


def local_colour(deletions: frozenset[Pair], omitted: int = -1) -> tuple[int, ...] | None:
    """Colours of the four borrowers and two active low-loan prototypes at T2."""
    lists = [(-1,) if i == omitted else tuple(c for c in range(RESERVE + 1) if (i, c) not in deletions) for i in range(4)]
    for row in product(*lists):
        if any(row[i] >= 0 and row[i] == row[j] for i in range(2) for j in range(2, 4)):
            continue
        a = next((c for c in ((0,) if omitted == 0 else (0, 1)) if c not in row[:2]), None)
        b = next((c for c in ((0,) if omitted == 2 else (0, 2)) if c not in row[2:]), None)
        if a is not None and b is not None:
            return (*row, a, b)
    return None


def check_floor(pts: list[Box], initial: list[int], blockers: dict[Pair, int], edges: set[Pair]) -> None:
    """Uniform old-site localization and an unrestricted eight-colour control."""
    for i, j in combinations(range(28), 2):
        dx = d2(pts[i], pts[j])
        require(dx.lo > SITE_SEP and ((i, j) in edges or dx.hi < UNIT_GAP), "bad site thresholds")
    delta = 1 - FLOOR
    near = 2 * delta / SITE_SEP
    require((1 - near) * SITE_SEP > delta and 2 * near < C and UNIT_GAP < FLOOR, "invalid transfer constants")
    for n in blockers.values():
        for i, x in enumerate(pts):
            same = initial[n] == initial[i] if i >= 28 else initial[n] in support(x)
            if i != n and same:
                require(d2(x, pts[n]).hi < Q(49, 50) < FLOOR, f"unstable frozen blocker {n} at {i}")
    ctrl = list(BASE)
    for gate, group in ((4, 0), (4, 2), (6, 0), (6, 1)):
        ctrl.extend((gate, group, group, group, group))
    ctrl.extend((7, 7, 5, 5))
    ctrl.extend(3 for _ in blockers)
    for key in ((0, 1), (2, 2)):
        ctrl[blockers[key]] = 0
    require(len(ctrl) == len(pts), "wrong cover length")
    for i, j in combinations(range(len(pts)), 2):
        if ctrl[i] == ctrl[j]:
            require(d2(pts[i], pts[j]).hi < FLOOR, f"unrestricted repeat at edge {i} {j}")


def check_guards(pts: list[Box], initial: list[int], blockers: dict[Pair, int], edges: set[Pair]) -> None:
    """Replay each comparator with actual activity on all strict guard rays."""
    t = Q(1, DEN)
    require(GAP + 5 * t < T2 < (1 - 2 * t) ** 2, "guard threshold loses the parent graph")
    initial = list(initial)
    parents = list(range(len(pts)))
    for i in range(8, 28):
        for j in sorted(support(pts[i])):
            ray = add(scale(pts[i], I.p(1 - t)), scale(anchor(j), I.p(t)))
            require(label(ray) == j, "non-strict guard ray")
            initial.append(j)
            parents.append(i)
    far = {(i, j) for i, j in combinations(range(len(initial)), 2) if tuple(sorted((parents[i], parents[j]))) in edges}
    active = {v for i, j in far if initial[i] == initial[j] for v in (i, j)}
    require(all(i in active for i in CHAINS) and not active.intersection(blockers.values()), "wrong actual guard activity")

    def replay(row: tuple[int, ...], omitted: int = -1, swap: Pair | None = None) -> None:
        alive = {(i, j) for i, j in far if omitted not in (i, j)}
        patch = {x for i, j in alive if initial[i] == initial[j] for x in (i, j)}
        result = list(initial)
        if swap is not None:
            index, hue = swap
            require(index not in patch and not any(index in e and all(v not in patch for v in e) for e in alive), "non-singleton move")
            result[index] = hue
        for v in patch:
            p = parents[v]
            if p in CHAINS:
                result[v] = row[p - CHAINS[0]]
            elif p in (9, 20):
                result[v] = row[4 + (p == 20)]
            elif 8 <= p < 28:
                group, role = divmod(p - 8, 5)
                result[v] = (0, 2, 0, 1)[group] if role else (4 if group < 2 else 7)
        require(result[:8] == list(BASE), "unpinned anchor")
        require(all(result[i] != result[j] for i, j in alive), f"guard replay conflict: {row}, {omitted}, {swap}")

    replay((8, 1, 0, 2, 0, 6))
    # Longer old rays of the full hull, absent from the short-guard simulation.
    alpha = I.p(Q(3, 2 * 10**7))
    for lay, own, foreign in ((9, 28, 29), (20, 30, 31)):
        ray = add(scale(pts[lay], I.p(1) - alpha), scale(anchor(0), alpha))
        require(label(ray) == 0 and d2(ray, pts[own]).hi < T2 < d2(ray, pts[foreign]).lo, "full-hull reserve flip witness")
    keys = frozenset(blockers)
    require(local_colour(keys) is None, "free-list normal form unexpectedly colours")
    for key, v in blockers.items():
        row = local_colour(keys - {key})
        if row is None:
            raise ValueError("not minimal over blocker deletions")
        replay(row, omitted=v)
    for i, v in enumerate(CHAINS):
        row = local_colour(keys, omitted=i)
        if row is None:
            raise ValueError("not minimal over borrower deletions")
        replay(row, omitted=v)
    for pair in combinations(range(RESERVE + 1), 2):
        for (i, j), v in blockers.items():
            if j not in pair:
                continue
            dest = pair[1] if pair[0] == j else pair[0]
            row = local_colour((keys - {(i, j)}) | {(i, dest)})
            if row is not None:
                replay(row, swap=(v, dest))
                break
        else:
            raise ValueError(f"common-pair comparator failed at {pair}")


def check_neutral_cut(pts: list[Box], *, mutate: bool) -> None:
    """A rational affine domination excludes a neutral full-support blackout."""
    def form(terms: tuple[Pair, ...]) -> tuple[Box, I]:
        v = tuple(I.p(0) for _ in range(9))
        energy = I.p(0)
        require(sum(w for _, w in terms) == 1000, "weights not normalized")
        for i, w in terms:
            require(w >= 0, "negative compatibility weight")
            a = I.p(Q(w, 1000))
            v = add(v, scale(pts[i], a))
            energy += a * dot(pts[i], pts[i])
        return v, energy

    def mag(x: I) -> Q:
        return max(abs(x.lo), abs(x.hi))

    for j in (4, 5):
        p, a = form(((9, 673), (31, 327)) if not mutate else ((9, 1000),))
        q, b = form(((1, 117), (2, 23), (9 - j, 169), (23, 184), (30, 507)))
        delta = sub(q, p)
        f = tuple(delta[k] + I.p(Q(85, 1000) * (2 * (k == j) - (k in (6, 7)))) for k in BASE)
        bound = 1 + (a - b + f[0]).hi + sum(mag(z - f[0]) for z in f[1:]) + Q(3, 2) * mag(delta[8])
        require(bound < Q(49, 50), f"neutral cut fails for {j}: {float(bound):.9f}")


def check() -> None:
    """Verify geometry, all eligible caps, and exact permitted deletion repairs at T2."""
    require(argv[1:] in ([], ["--mutate"], ["--mutate-cut"]), "unknown arguments")
    pts, initial, edges, blockers = fixture(mutate=argv[1:] == ["--mutate"])
    active = {v for i, j in edges if initial[i] == initial[j] for v in (i, j)}
    # Retained rays in full K supply the missing initial matches.
    for lay, v, own in zip(TARGETS, CHAINS, LABELS, strict=True):
        t = I.p(Q(1, DEN))
        ray = add(scale(pts[lay], I.p(1) - t), scale(anchor(own), t))
        require(label(ray) == own and d2(ray, pts[v]).lo > T2, "missing ray activation")
        active.update((v, lay))
    for i, own in enumerate(LABELS):
        found = {j for (k, j), b in blockers.items() if k == i and b not in active}
        require(found == set(BASE) - {own}, f"missing actual deletions at borrower {i}: {sorted(found)}")
    require(all(edge in edges for edge in zip(TARGETS, CHAINS, strict=True)), "lost unit demand")
    require(len(pts) == 60 and len(edges) == 92, "wrong fixture cardinalities")
    check_floor(pts, initial, blockers, edges)
    check_guards(pts, initial, blockers, edges)
    check_neutral_cut(pts, mutate=argv[1:] == ["--mutate-cut"])
    print("60 exact sites, 92 unit edges: four (own,8) actual lists at all inherited eligible caps.")
    print("Low-only frozen loans fail; unrestricted eight-colouring passes over the entire cap interval.")
    print("At T²=1-10^-7, all 32 addition deletions and all 36 singleton-pair repairs pass on the short guards.")
    print("Neutral borrower cannot meet the fixed layer and both opposite borrowers: cap 49/50 squared.")


if __name__ == "__main__":
    check()
