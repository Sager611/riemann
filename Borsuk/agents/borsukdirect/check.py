"""Exact Q(√2,√3,√7,√11) audit; direct independent-set colouring."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import isqrt, prod

PRIMES = (2, 3, 7, 11)
RAD = tuple(prod(p for i, p in enumerate(PRIMES) if m & (1 << i)) for m in range(16))
N = 16
type A = tuple[F, ...]
type Point = tuple[A, ...]


def atom(num: int, den: int = 1, mask: int = 0) -> A:
    return tuple(F(num, den) if i == mask else F(0) for i in range(N))


def add(x: A, y: A) -> A:
    return tuple(a + b for a, b in zip(x, y, strict=True))


def neg(x: A) -> A:
    return tuple(-a for a in x)


def mul(x: A, y: A) -> A:
    result = [F(0)] * N
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b:
                    result[i ^ j] += a * b * RAD[i & j]
    return tuple(result)


def sign(x: A) -> int:
    if not any(x):
        return 0
    # Distinct square-free radical monomials are a Q-basis.
    bits = 16
    while bits <= 512:
        scale = 1 << bits
        lo = hi = x[0]
        for q, d in zip(x[1:], RAD[1:], strict=True):
            lower = F(isqrt(d * scale * scale), scale)
            upper = lower + F(1, scale)
            lo += q * (lower if q >= 0 else upper)
            hi += q * (upper if q >= 0 else lower)
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        bits *= 2
    raise ArithmeticError("nonzero sign not separated")


def plus(x: Point, y: Point) -> Point:
    return tuple(add(a, b) for a, b in zip(x, y, strict=True))


def times(s: A, x: Point) -> Point:
    return tuple(mul(s, a) for a in x)


def dot(x: Point, y: Point) -> A:
    out = atom(0)
    for a, b in zip(x, y, strict=True):
        out = add(out, mul(a, b))
    return out


def sq(x: Point, y: Point) -> A:
    delta = plus(x, times(atom(-1), y))
    return dot(delta, delta)


def le(x: A, y: A) -> bool:
    return sign(add(x, neg(y))) <= 0


def abs_alg(x: A) -> A:
    return x if le(atom(0), x) else neg(x)


def largest(values: tuple[A, ...]) -> A:
    result = values[0]
    for value in values[1:]:
        if le(result, value):
            result = value
    return result


def check(test: bool, message: str) -> None:
    if not test:
        raise ValueError(message)


def masks(points: tuple[Point, ...]) -> tuple[int, ...]:
    return tuple(
        sum(1 << j for j, y in enumerate(points) if sq(x, y) == atom(3)) for x in points
    )


def colourable(adj: tuple[int, ...], count: int) -> bool:
    """Exhaust all stable-set covers; eliminate colour-name symmetry."""
    size = 1 << len(adj)
    stable = bytearray(size)
    stable[0] = 1
    for m in range(1, size):
        b = m & -m
        stable[m] = stable[m - b] and not (adj[b.bit_length() - 1] & m)

    @cache
    def cover(m: int, k: int) -> bool:
        if k == 1:
            return bool(stable[m])
        if not m or stable[m]:
            return True
        b = m & -m
        rem = (m - b) & ~adj[b.bit_length() - 1]
        s = rem
        while True:
            if stable[s] and cover(m ^ (s | b), k - 1):
                return True
            if not s:
                return False
            s = (s - 1) & rem

    return cover(size - 1, count)


def rings() -> tuple[tuple[Point, ...], Point, Point]:
    z = atom(0)
    pairs = ((atom(1), z), (atom(-1, 2), atom(1, 2, 2)), (atom(-1, 2), atom(-1, 2, 2)))
    a = tuple((p, q, z, z, z) for p, q in pairs)
    m = tuple(times(atom(1, 2, 2), (z, z, p, q, z)) for p, q in pairs)
    b = tuple(
        plus(
            times(atom(-1, 3, 2), (z, z, p, q, z)),
            times(atom(1, 3, 3), (z, z, neg(q), p, z)),
        )
        for p, q in pairs
    )
    mesh = tuple(plus(times(atom(-1, 2), h), m_r) for m_r in m for h in a)
    x = plus(
        plus(times(atom(-3, 4), a[0]), times(atom(-1, 2), a[1])),
        plus(times(atom(1, 4), m[0]), (z, z, z, z, atom(1, 8, 10))),
    )
    y = plus(
        plus(times(atom(-1, 3), a[0]), times(atom(-2, 3), a[1])),
        plus(times(atom(1, 3), m[1]), (z, z, z, z, atom(-1, 6, 6))),
    )
    return a + mesh + b, x, y


def check_core(core: tuple[Point, ...]) -> None:
    zero: Point = (atom(0),) * 5
    check(all(sq(p, zero) == atom(1) for p in core), "core unit norms")
    for i, j in combinations(range(15), 2):
        if j < 3:
            expected = atom(3)
        elif i < 3:
            expected = atom(2) if j >= 12 else atom(3, 1 if i == (j - 3) % 3 else 2)
        elif j < 12:
            r, c = divmod(i - 3, 3)
            s, d = divmod(j - 3, 3)
            expected = atom(9 * (r != s) + 3 * (c != d), 4)
        elif i < 12:
            delta = ((i - 3) // 3 - (j - 12)) % 3
            expected = (
                atom(3)
                if not delta
                else add(atom(3, 2), atom(-1 if delta == 1 else 1, 2, 3))
            )
        else:
            expected = atom(3)
        check(sq(core[i], core[j]) == expected, f"core square {i},{j}")
    old = tuple((3 + 3 * r, 4 + 3 * r, 5 + 3 * r, 12 + (r - 1) % 3) for r in range(3))
    for row in old:
        for i, j in combinations(row, 2):
            check(sign(add(sq(core[i], core[j]), atom(-3, 4))) <= 0, "old 3/4")
    adj = masks(core)
    check(not colourable(adj, 4), "unexpected unrestricted four-cover")
    check(colourable(adj, 5), "no strict five-cover")
    actual = tuple([0, 1, 2] + [3 + r for r in range(3) for _ in range(3)] + [4, 5, 3])
    check(
        all(
            actual[i] != actual[j] or sign(add(sq(core[i], core[j]), atom(-3, 4))) <= 0
            for i, j in combinations(range(15), 2)
        ),
        "six anchors at 3/4",
    )


def check_extensions(core: tuple[Point, ...], x: Point, y: Point) -> None:
    a = core[:3]
    minus = atom(-1)
    xx = times(minus, plus(a[0], x))
    yy = times(minus, plus(a[1], y))
    zero: Point = (atom(0),) * 5
    four = (x, xx, y, yy)
    check(all(sq(p, zero) == atom(1) for p in four), "tilted unit norms")
    for p in four:
        for c in core:
            check(
                sign(add(sq(p, c), atom(-3))) <= 0, "tilted site incompatible with core"
            )
    for p, i in ((x, 0), (xx, 0), (y, 1), (yy, 1)):
        check(sq(p, a[i]) == atom(3), "near site type")
        check(all(sq(p, a[j]) != atom(3) for j in range(3) if j != i), "multiple types")
    expected = tuple(
        add(atom(n, 16), atom(s, 8, 12))
        for n, s in ((25, 1), (39, -1), (35, -1), (45, 1))
    )
    for k, (p, q) in enumerate(((x, y), (xx, y), (x, yy), (xx, yy))):
        d = sq(p, q)
        check(d == expected[k], "mirror-pair square")
        check((sign(add(d, atom(-3))) > 0) == (k == 3), "mirror-pair compatibility")
    for p, q in ((x, xx), (y, yy)):
        check(sq(p, q) == atom(3), "own mirror square")
    # Each separately legal completion also has the original opposite-free pair.
    for extension in ((x, y, xx), (x, y, yy)):
        anchor = (0, 1, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5, 4, 5, 3)
        check(
            extend(masks(core + extension), anchor),
            "legal mixed mirror does not extend",
        )


def extend(adj: tuple[int, ...], cs: tuple[int, ...]) -> bool:
    i = len(cs)
    return i == len(adj) or any(
        all(not (adj[i] & (1 << j)) or c != d for j, d in enumerate(cs))
        and extend(adj, (*cs, c))
        for c in range(6)
    )


def envelope_labels(core: tuple[Point, ...], x: Point) -> set[int]:
    a = core[:3]
    norms = dot(x, x)
    supports = tuple(dot(x, a_i) for a_i in a)
    level = largest(supports)
    labels = {i for i, s in enumerate(supports) if le(atom(3, 4), s)}
    if le(norms, atom(4, 9)):
        labels.add(0)
    m = tuple(plus(core[3 + 3 * r], times(atom(1, 2), a[0])) for r in range(3))
    row_scores = tuple(dot(x, m_r) for m_r in m)
    h = x[4]
    t = mul(atom(1, 2), add(atom(1), neg(level)))
    if (
        le(level, atom(3, 4))
        and le(add(norms, neg(mul(h, h))), atom(11, 18))
        and all(le(abs_alg(p), t) and le(abs_alg(p), atom(3, 8)) for p in row_scores)
    ):
        if le(atom(0), h):
            labels.add(3)
        if le(h, atom(0)):
            labels.update(3 + r for r in (1, 2) if le(row_scores[3 - r], row_scores[r]))
    return labels


def check_envelope(
    core: tuple[Point, ...], x: Point, y: Point, *, mutate: bool
) -> None:
    xx = times(atom(-1), plus(core[0], x))
    yy = times(atom(-1), plus(core[1], y))
    boundary = times(atom(3, 4), core[0])
    z = atom(0)
    low = (atom(-1, 2), z, z, atom(1, 2), atom(1, 2, 1))
    mate = times(atom(-1), plus(core[0], low))
    outsider = plus(times(atom(-1, 2), core[14]), (z, z, z, z, atom(1, 2, 2)))
    top_score = add(add(atom(1, 4), low[4]), atom(-1, 4, 2))
    check(not le(top_score, atom(2, 5)), "protected top point")
    check(envelope_labels(core, low) == {3}, "protected top-to-reserve movement")
    check(envelope_labels(core, boundary) == {0, 3, 4, 5}, "boundary labels")
    check(not envelope_labels(core, outsider), "outsider unexpectedly in envelope")
    check(all(le(sq(outsider, q), atom(3)) for q in core), "outsider not compatible")
    check(sq(outsider, core[14]) == atom(3), "unguarded height rule should collide")
    fixed = (0, 1, 2, *(range(3) if mutate else (1, 2, 0)), 4, 4, 4, 5, 5, 5, 4, 5, 3)
    check(
        all(
            le(sq(outsider, q), atom(35, 12))
            for c, q in zip(fixed, core, strict=True)
            if c == 0
        ),
        "outsider A0 repair",
    )
    for inserts in ((x, y, xx, boundary), (x, y, yy, boundary), (low, mate, boundary)):
        points = core + inserts
        lists = [{c} for c in fixed] + [envelope_labels(core, p) for p in inserts]
        check(all(lists), "envelope lost a label")
        for i, j in combinations(range(len(points)), 2):
            check(
                le(sq(points[i], points[j]), atom(3)), "incompatible envelope control"
            )
            if lists[i] & lists[j]:
                check(
                    le(sq(points[i], points[j]), atom(35, 12)),
                    f"envelope collision {i},{j}",
                )


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="send grid row zero to its own contacts"
    )
    options = parser.parse_args()
    core, x, y = rings()
    check_core(core)
    check_extensions(core, x, y)
    check_envelope(core, x, y, mutate=options.mutate)
    print(
        "15 sites: exact squares, old three at 3/4, unrestricted four UNSAT, five SAT"
    )
    print("tilted controls: only the double-mirror pair is incompatible")
    print("envelope: active labels pass mixed and boundary checks; outsider compatible")


if __name__ == "__main__":
    main()
