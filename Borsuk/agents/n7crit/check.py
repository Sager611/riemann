"""Exact arithmetic checks, not a search or geometry infeasibility solver."""

from fractions import Fraction
from itertools import combinations, product
from math import factorial


def require(condition: bool, label: str) -> None:
    """Fail closed, including with Python's -O."""
    if not condition:
        raise AssertionError(label)


def edge(p: int, q: int, a: int, b: int) -> bool:
    """Circular adjacency."""
    return q <= (b - a) % p <= p - q


def long_pattern(q: int, t: int, shift: int) -> bool:
    """Check the two witness edges and four wing-intersection bounds."""
    p = 3 * q - t
    a0, a1, b0, b1 = q, q + shift, 2 * q, 2 * q + shift
    return (
        all(t <= (b - a) % p < q for a, b in ((a0, a1), (b0, b1), (a1, b0)))
        and edge(p, q, a0, b1)
        and edge(p, q, a0, b0)
        and edge(p, q, a1, b1)
        and all(
            edge(p, q, 0, a0)
            and edge(p, q, 0, a1)
            and edge(p, q, s, b0)
            and edge(p, q, s, b1)
            for s in range(2 * t, q)
        )
    )


def proof_offsets(q: int, t: int) -> None:
    """Sanity-check offsets in the paper proof on one parameter pair."""
    p = 3 * q - t
    require(edge(p, q, 0, q) and edge(p, q, q, 2 * q), "witness flank")
    require(all(edge(p, q, s, 2 * q) for s in range(t, q)), "witness join")
    require(long_pattern(q, t, t), "long-disjoint witness")
    require(
        all(edge(p, q, a, b) for a, b in product((0, t), (q + t, q + 2 * t))),
        "cover square",
    )
    for h in (t,) if q == 3 * t else (t, t + 1):
        require(t <= h < q and 2 * t <= q - h < q, "forbidden shift range")
        require(edge(p, q, q, 2 * q + h), "forbidden shift cross edge")
    if q == 3 * t:
        require(q + t == 4 * t, "equality parity")


def squared_gap(c: int, d: int) -> int:
    """Squared Euclidean gap of unscaled sign rows."""
    return sum(4 * (((c ^ d) & v).bit_count() % 2) for v in range(1, 8))


def boundary() -> None:
    """Verify the exact 7D unit-edge map at the chromatic threshold."""
    vertices = list(product(range(8), range(3)))
    for (i, a), (j, b) in combinations(vertices, 2):
        distance2 = squared_gap((i - a) % 8, (j - b) % 8)
        require(distance2 <= 16, "diameter")
        if i == j or edge(8, 3, i, j):
            require(distance2 == 16, "unit edge")
    require(all(squared_gap(c, d) == 16 for c, d in combinations(range(8), 2)), "K8")


def check_deletion() -> None:
    """Verify the nominee's one-block deletion colouring."""
    bases = [i % 11 for i in range(1, 33)]
    require(bases.count(0) == 2, "deleted block")
    require(all(bases.count(i) == 3 for i in range(1, 11)), "other blocks")
    for start in range(0, len(bases), 4):
        color_class = bases[start : start + 4]
        pairs = combinations(color_class, 2)
        require(
            all(a != b and not edge(11, 4, a, b) for a, b in pairs),
            "vertex-deletion colouring",
        )


def cosine_polynomial(x: Fraction, n: int) -> Fraction:
    """Taylor polynomial through degree 2n."""
    terms = ((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(n + 1))
    return sum(terms, Fraction(0))


def theta_arithmetic() -> None:
    """Check rational inequalities used in the cosine certificate."""
    lower, upper = Fraction(157, 50), Fraction(22, 7)
    require(cosine_polynomial(3 * upper / 11, 3) > Fraction(13, 20), "a lower")
    require(cosine_polynomial(3 * lower / 11, 2) < Fraction(33, 50), "a upper")
    require(cosine_polynomial(upper / 11, 1) > Fraction(19, 20), "b lower")
    require(cosine_polynomial(4 * lower / 11, 2) < Fraction(21, 50), "c upper")
    weight_gap = 4 * Fraction(19, 20) - 5 * Fraction(33, 50) - Fraction(21, 50)
    require(weight_gap > 0, "weight")


def main() -> None:
    """Run named arithmetic cases and the short-shift regression."""
    for q, t in ((3, 1), (4, 1), (7, 2), (11, 3)):
        proof_offsets(q, t)
    require(not long_pattern(7, 2, 1), "mutant used uncertified short overlaps")
    boundary()
    check_deletion()
    theta_arithmetic()
    print(
        "OK exact: offsets at 8/3, 11/4, 19/7, 30/11; short shift rejected; "
        "K8 placement; deletion; theta bounds",
    )


if __name__ == "__main__":
    main()
