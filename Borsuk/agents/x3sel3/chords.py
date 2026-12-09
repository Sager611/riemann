"""Exact rational replay for the lower-band near-pair chord bound."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb
from sys import stdout


def require(ok: bool, message: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(message)


def poly_mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(
        sum(a[j] * b[k - j] for j in range(len(a)) if 0 <= k - j < len(b))
        for k in range(len(a) + len(b) - 1)
    )


def bernstein(p: tuple[int, ...], a: Q, b: Q) -> tuple[Q, ...]:
    n = len(p) - 1
    power = tuple(
        (b - a)**j * sum(p[k] * comb(k, j) * a**(k - j) for k in range(j, n + 1))
        for j in range(n + 1)
    )
    return tuple(sum(power[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
                 for i in range(n + 1))


def constants(*, mutate: bool) -> None:
    low, high, h = Q(1521, 5000), Q(329, 1000), Q(1, 16)
    ts = Q(999, 1000)**2
    eps = 1 - ts
    c = Q(1, 2) / high - 1, Q(1, 2) / low - 1
    cs = high - h
    require(0 < Q(519, 1000) <= c[0] <= c[1] <= Q(644, 1000) < Q(2, 3), "c bracket")
    require((ts + h) / 2 > Q(53, 100), "K lower bound")
    require(2 * low > (ts + h) / 2 + h, "kappa below 1")
    require(4 * (low - h) > ts - h > cs, "monotonic product and positive a star")
    require(cs / high < Q(9001, 10000)**2, "C/R")
    require(low < Q(5516, 10000)**2, "low R upper")
    require(low - h > Q(4916, 10000)**2, "low C lower")
    require(ts - h < Q(9673, 10000)**2, "S upper")
    require(Q(5516, 10000) * Q(4757, 10000) < Q(21, 80), "R a star upper")
    a = Q(157, 200)
    require(Q(9001, 10000) - (h - eps) / (2 * Q(21, 80)) < a, "cos A bound")
    # cos(2A + arccos(-1/4)) > 22/25, A = arccos(-a).
    require((a / 2)**2 * 15 * (1-a*a) > (Q(22, 25) + (2*a*a-1)/4)**2, "width cosine")
    require(Q(1, 2) < a*a < Q(3, 4), "135° < A < 150°")
    require(cs < Q(517, 1000)**2, "upper W length")
    require((ts - 2*high + h)**2 > 4*cs*Q(389, 1000)**2, "lower W length")
    lo_b, hi_b = Q(1, 4), Q(39, 100)
    require((ts - 2*high + hi_b/4)**2 > 4*cs*(high-hi_b**2), "upper b length")
    # Mutant increases the chord bound enough to permit cancellation.
    cos_width = Q(87 if mutate else 88, 100)
    cap_w = Q(128, 1000)**2 + 2*cs*(1-cos_width)
    floor_b = (2*lo_b**2 + 2*lo_b*hi_b - hi_b**2)/2
    require(cap_w + eps < floor_b, "four-point cancellation excluded")
    stdout.write(f"Exact W product cap {cap_w}, b-dot floor {floor_b}; gap {floor_b-cap_w-eps}\n")


def angular() -> None:
    n, d = (12, 212), (7, -1)
    xx = poly_mul((16,), poly_mul(n, n))
    xy = poly_mul((200, 0, -400), poly_mul(n, d))
    yy = poly_mul((625, 0, -40000, 0, 40000), poly_mul(d, d))
    p = tuple(sum(q[j] for q in (xx, xy, yy) if j < len(q)) for j in range(len(yy)))
    cuts = Q(519, 1000), Q(11, 20), Q(644, 1000)
    minima = tuple(min(bernstein(p, a, b)) for a, b in zip(cuts, cuts[1:], strict=False))
    require(all(v > 0 for v in minima), "positive angular polynomial on both pieces")
    stdout.write(f"Polynomial coefficients {p}; Bernstein floors {tuple(int(v) for v in minima)}\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="weaken the chord bound")
    constants(mutate=parser.parse_args().mutate)
    angular()
