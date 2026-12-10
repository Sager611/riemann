"""Outward-integer replay of the doubled odd cycle and the strip bounds."""
# ruff: noqa: INP001

import sys
from fractions import Fraction
from math import factorial, gcd, isqrt

Interval = tuple[int, int]
Point = tuple[Interval, Interval, Interval, Interval, Interval]
Site = tuple[str, int, int, Point]
S = 1 << 38
N = 45
M = (N - 1) // 2


def _check(test: bool, why: str) -> None:  # noqa: FBT001 (predicate, not option)
    if not test:
        sys.stderr.write(f"FAIL: {why}\n")
        raise SystemExit(1)


def _q(n: int, d: int = 1) -> Interval:
    _check(d > 0, "positive denominator")
    return n * S // d, -(-n * S // d)


def _add(a: Interval, b: Interval) -> Interval:
    return a[0] + b[0], a[1] + b[1]


def _neg(a: Interval) -> Interval:
    return -a[1], -a[0]


def _sub(a: Interval, b: Interval) -> Interval:
    return _add(a, _neg(b))


def _mul(a: Interval, b: Interval) -> Interval:
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(p) // S, -(-max(p) // S)


def _div(a: Interval, b: Interval) -> Interval:
    _check(b[0] > 0, "positive interval denominator")
    return _mul(a, (S * S // b[1], -(-S * S // b[0])))


def _sq(a: Interval) -> Interval:
    x, y = a[0] ** 2, a[1] ** 2
    return (0 if a[0] <= 0 <= a[1] else min(x, y) // S), -(-max(x, y) // S)


def _root(a: Interval) -> Interval:
    _check(a[0] >= 0, "nonnegative square-root interval")
    hi = isqrt(a[1] * S)
    return isqrt(a[0] * S), hi + (hi * hi < a[1] * S)


def _atan_bounds(d: int) -> tuple[Fraction, Fraction]:
    lo = sum(
        (Fraction((-1) ** k, (2 * k + 1) * d ** (2 * k + 1)) for k in range(12)),
        Fraction(),
    )
    return lo, lo + Fraction(1, 25 * d**25)


lo5, hi5 = _atan_bounds(5)
lo239, hi239 = _atan_bounds(239)
pi_lo, pi_hi = 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239
PI = (
    _q(pi_lo.numerator, pi_lo.denominator)[0],
    _q(pi_hi.numerator, pi_hi.denominator)[1],
)
_check(pi_hi / 2 < Fraction(11, 7), "sine range")
_check(Fraction(11, 7) ** 19 * S < factorial(19), "sine tail < 1 scaled unit")


def _sin_pi(k: int, d: int) -> Interval:
    k %= 2 * d
    flip = k >= d
    if flip:
        k -= d
    k = min(k, d - k)
    if k == 0:
        return _q(0)
    if 2 * k == d:
        return _q(-1 if flip else 1)
    x = _mul(PI, _q(k, d))
    s = term = x
    for j in range(1, 9):
        term = _mul(_mul(term, _sq(x)), _q(1, (2 * j) * (2 * j + 1)))
        s = _add(s, term if j % 2 == 0 else _neg(term))
    s = s[0] - 1, s[1] + 1
    return _neg(s) if flip else s


def _cos_pi(k: int, d: int) -> Interval:
    return _sin_pi(d + 2 * k, 2 * d)


def _norm2(a: tuple[Interval, ...]) -> Interval:
    terms = tuple(_sq(v) for v in a)
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def _lt(a: Interval, b: Interval) -> bool:
    return a[1] < b[0]


def _contains(a: Interval, b: Interval) -> bool:
    return a[0] <= b[0] <= b[1] <= a[1]


EPS = _q(1, 65536)
THREE = _q(3)
D2 = _sub(THREE, EPS)
RADIUS2 = _div(_sub(THREE, _mul(_q(1, 2), EPS)), _mul(_q(4), _sq(_cos_pi(1, 2 * N))))
RADIUS = _root(RADIUS2)
E = _q(1, 1000)
LOW2 = _add(RADIUS2, _sq(E))
R = _root(_q(3, 4))
P = _div(_sub(_q(2), LOW2), _mul(_mul(_q(2), RADIUS), _cos_pi(1, N)))
T = _mul(_q(1, 4), _add(_q(1), _root(_sub(_q(9), _mul(_q(12), _sq(P))))))
Z = _div(_sub(_q(1), T), _root(_q(3)))
ZERO = _q(0)
H_STRIP = _sub(_q(2, 5), _q(1, 20480))


def _sites(*, mutate: bool) -> list[Site]:
    out: list[Site] = [
        ("contact", 0, 0, (_q(1), ZERO, ZERO, ZERO, ZERO)),
        ("contact", 1, 0, (_q(-1, 2), R, ZERO, ZERO, ZERO)),
        ("contact", 2, 0, (_q(-1, 2), _neg(R), ZERO, ZERO, ZERO)),
    ]
    for sign in (-1, 1):
        sg = _q(sign)
        out.append(("apex", 0, sign, (_q(-1, 2), ZERO, ZERO, ZERO, _mul(sg, R))))
        for j in range(N):
            low = (
                ZERO,
                _mul(sg, E),
                _mul(RADIUS, _cos_pi(2 * j, N)),
                _mul(RADIUS, _sin_pi(2 * j, N)),
                ZERO,
            )
            out.append(("low", j, sign, low))
            k = 2 * j if mutate and sign == 1 and j == 0 else 2 * j + 1
            clone = (
                T,
                ZERO,
                _neg(_mul(P, _cos_pi(k, N))),
                _neg(_mul(P, _sin_pi(k, N))),
                _mul(sg, Z),
            )
            out.append(("clone", j, sign, clone))
    return out


def _pair_class(a: Site, b: Site) -> int:
    g, j, s, _ = a
    h, k, t, _ = b
    if g > h:
        return _pair_class(b, a)
    if g == h:
        if g in ("contact", "apex"):
            return 2
        return int(g == "low" and (j - k) % N in (M, M + 1))
    if g == "apex":
        return 2 if (h == "clone" and s != t) or (h == "contact" and k == 0) else 0
    if g == "clone" and h == "low":
        return 2 if (k - j) % N in (0, 1) else 0
    return 0


def _owners(site: Site) -> frozenset[int]:
    kind, j, sign, x = site
    w, g = x[:2]
    p = _mul(_q(-1, 2), w)
    scores = (w, _add(p, _mul(R, g)), _sub(p, _mul(R, g)))
    if kind == "apex":
        _check(
            scores[1] == scores[2] == _q(1, 4) and _lt(scores[0], scores[1]),
            "both apex owner ties",
        )
        return frozenset((1, 2))
    owner = (
        0 if kind == "clone" else j if kind == "contact" else (1 if sign == 1 else 2)
    )
    _check(
        all(i == owner or _lt(scores[i], scores[owner]) for i in range(3)),
        "unique W owner",
    )
    return frozenset((owner,))


def _low_colour(j: int) -> int:
    k = j * pow(M, -1, N) % N
    return 5 if k == N - 1 else 3 + k % 2


def _base_high(site: Site) -> int:
    kind, j, sign, _ = site
    if kind == "clone":
        return (3 if sign == 1 else 4) if j == 0 else 0
    if kind == "apex":
        return 5 if sign == -1 else 1
    return j


def _check_overlap(sites: list[Site], adj: list[set[int]]) -> None:
    # c = c0 and f0 points along clone 0. These 3 clone columns are deep.
    m = _mul(P, _cos_pi(2, N))
    _check(_lt(_sub(_add(T, Z), m), H_STRIP), "three witness columns residual")
    _check(_lt(_add(_q(1, 4), _neg(R)), H_STRIP), "negative apex residual")
    _check(_lt(_q(2, 5), _add(_q(1, 4), R)), "positive apex top")
    _check(_lt(E, H_STRIP), "all lows residual at z=0")
    for i, a in enumerate(sites):
        if a[0] != "low":
            for j in adj[i]:
                b = sites[j]
                if b[0] != "low":
                    _check(
                        _base_high(a) != _base_high(b), "witness high colouring proper",
                    )
            continue
        if a[1] not in (0, 1):
            continue
        neighbours = [sites[j] for j in adj[i] if sites[j][0] != "low"]
        twice_two = 2 * 2
        _check(
            len(neighbours) == twice_two
            and all(b[0] == "clone" and b[1] in (N - 1, 0, 1) for b in neighbours),
            "no frozen deletion for the four witness lows",
        )
        mask = 63
        for b in neighbours:
            mask &= ~(1 << _base_high(b))
        expected = (1 << 1) | (1 << 2) | (1 << 5)
        _check(
            mask == expected,
            f"actual overlapping pressure mask {mask}, expected {expected}",
        )


def _check_bounds() -> None:
    f = Fraction
    low2 = f(769, 1024)
    d2 = 3 - f(1, 65536)
    dd = f(".063")
    rl = f(".867")
    mm = d2 - 1 - low2
    _check(
        4 * low2 - d2 < dd**2 and d2 > f("1.732") ** 2 and low2 < rl**2,
        "low antipodal and radius bounds",
    )
    _check(
        f("1.733") ** 2 > f(3)
        and f("1.415") ** 2 > f(2)
        and f("1.415") * dd < f(".09")
        and (f(".8") + (2 + f("1.733")) * dd) * 2 / 3 < f(".691")
        and f(".865") ** 2 - f(".691") ** 2 - f(".09") ** 2 > f(".51") ** 2,
        "thin-strip low colour classes",
    )
    _check(
        f(".733") ** 2 + f(".5") ** 2 < f(".888") ** 2
        and f(".4") + rl * f(".888") + rl * dd + 2 * rl * f(".012") < mm
        and f(".71") ** 2 > 2 * (1 + low2) - d2,
        "reserve screens",
    )
    _check(
        f(".49") ** 2 + f(".72") ** 2 < f(".872") ** 2
        and f(".882") * rl - (f(".4") - f(1, 20480)) / 2 < mm / 2
        and low2 - f(".49") < f(".512") ** 2
        and f(".74") * f(".512") + f(".23") * rl < mm / 2
        and f(".09") ** 2 + f("1.48") ** 2 + f(".44") ** 2 < d2,
        "simultaneous owner loans",
    )


def _replay(*, mutate: bool, mutate_tie: bool) -> None:
    _check_bounds()
    _check(N % 2 == 1 and gcd(M, N) == 1, "one odd step cycle")
    _check(_lt(_q(3, 4), LOW2) and _lt(LOW2, _q(769, 1024)), "low radii")
    _check(_lt(_q(63, 100), T) and _lt(T, _q(70, 100)), "corridor W")
    _check(
        _lt(_q(72, 100), _mul(P, _cos_pi(1, N)))
        and _lt(P, _q(73, 100))
        and _lt(_q(17, 100), Z)
        and _lt(Z, _q(21, 100)),
        "corridor and ring support",
    )
    sites = _sites(mutate=mutate)
    counts = [0, 0, 0]
    adj: list[set[int]] = [set() for _ in sites]
    for j, a in enumerate(sites):
        point = a[3]
        expected = LOW2 if a[0] == "low" else _q(1)
        _check(_contains(_norm2(point), expected), f"norm identity {j}")
        _check(_lt(_q(73, 100), _root(_norm2(point))), f"no central loan {j}")
        outside = (
            _lt(LOW2, _sq(_q(97, 100)))
            if a[0] == "low"
            else (_lt(_sq(_q(3, 100)), _norm2(point[:2])))
        )
        _check(a[0] == "contact" or outside, f"no patch loan {j}")
        _owners(a)
        for i, b in enumerate(sites[:j]):
            k = _pair_class(a, b)
            d2 = _norm2(tuple(_sub(u, v) for u, v in zip(point, b[3], strict=True)))
            good = (
                _lt(d2, D2)
                if k == 0
                else _lt(D2, d2)
                and (_lt(d2, THREE) if k == 1 else _contains(d2, THREE))
            )
            _check(_lt(ZERO, d2) and good, f"pair {i},{j}, class {k}")
            counts[k] += 1
            if not k:
                continue
            adj[i].add(j)
            adj[j].add(i)
            if a[0] == b[0] == "low":
                _check(
                    _low_colour(a[1]) != _low_colour(b[1]), "ring reserve assignment",
                )
            if a[0] == "clone" or b[0] == "clone":
                other = a if b[0] == "clone" else b
                possible = _owners(other)
                if mutate_tie and other[0] == "apex":
                    possible |= {0}
                _check(0 not in possible, f"A0 blocked by frozen choice at {i},{j}")
    _check(counts == [16384, 180, 456], "pair counts")
    _check_overlap(sites, adj)
    sys.stdout.write("short/strict-near/unit: 16384 180 456\n")
    sys.stdout.write(
        "clone A0 safe under all frozen choices; four actual masks 63 -> 38\n",
    )


if __name__ == "__main__":
    argv = sys.argv[1:]
    _check(argv in ([], ["--mutate"], ["--mutate-tie"]), "bad arguments")
    _replay(mutate=argv == ["--mutate"], mutate_tie=argv == ["--mutate-tie"])
