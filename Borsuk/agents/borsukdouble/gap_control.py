"""A charged bearing gap with both exact activation witnesses and a real deletion."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations

type K = tuple[Q, Q]
type V = tuple[K, K, K, Q]


def _k(a: int = 0, b: int = 0, d: int = 1) -> K:
    return Q(a, d), Q(b, d)


def _signed(x: K) -> int:
    a, b = x
    z = a + b if a * b >= 0 else (a * a - 3 * b * b) * (1 if a > 0 else -1)
    return (z > 0) - (z < 0)


def _dot(x: V, y: V) -> K:
    rr, ss = 26 * x[3] * y[3], Q(0)
    for (a, b), (c, d) in zip(x[:3], y[:3], strict=True):
        rr += a * c + 3 * b * d
        ss += a * d + b * c
    return rr, ss


def _require(ok: bool, what: str) -> None:  # noqa: FBT001
    if not ok:
        raise SystemExit(what)


def _check(*, mutate: bool) -> None:
    sites: list[V] = [
        (_k(-1, 0, 2), _k(0, 1, 2), _k(), Q(0)),  # contacts 0, 1, 2
        (_k(-1, 0, 2), _k(0, -1, 2), _k(), Q(0)),
        (_k(1), _k(), _k(), Q(0)),
        (_k(-1, 0, 2), _k(), _k(-1, 0, 6), Q(1, 6)),  # rim endpoints 3, 4
        (_k(-1, 0, 2), _k(), _k(-1, 0, 6), Q(-1, 6)),
        (_k(-1, 0, 2), _k(), _k(1, 0, 6), Q(-1, 6)),  # their rim witnesses
        (_k(-1, 0, 2), _k(), _k(1, 0, 6), Q(1, 6)),
        (_k(4, 0, 5), _k(), _k(3, 0, 5), Q(0)),  # complementary end and witness
        (_k(-4, 3, 10), _k(), _k(-3, -4, 10), Q(0)),
    ]
    if mutate:
        sites.pop()
    unit = (Q(-1, 2), Q(0))
    _require(all(_dot(x, x) == _k(1) for x in sites), "unit radii")
    pairs = {(i, j): _dot(x, y) for (i, x), (j, y) in combinations(enumerate(sites), 2)}
    _require(
        all(_signed((a + Q(1, 2), b)) >= 0 for a, b in pairs.values()), "diameter cap"
    )
    _require(
        all(pairs.get(edge) == unit for edge in ((3, 5), (4, 6), (7, 8))),
        "both activation channels",
    )
    _require(
        all(pairs[(i, 7)] == unit and pairs[(2, i)] == unit for i in (3, 4)),
        "short edges and exterior deletion",
    )
    _require(all(sites[i][:2] == sites[3][:2] for i in (4, 5, 6)), "one fibre")
    for i in (3, 4):
        transverse = _dot(
            (_k(), _k(), sites[i][2], sites[i][3]),
            (_k(), _k(), sites[7][2], sites[7][3]),
        )
        _require(
            transverse == _k(-1, 0, 10) and 4 * transverse[0] ** 2 < Q(3, 4) * Q(9, 25),
            "bearing strictly between 90 and 120 degrees",
        )
    labels = (0, 1, 2, 0, 0, 3, 3, 2, 4)
    _require(
        all(pairs[(i, j)] != unit for i, j in pairs if labels[i] == labels[j]),
        "simultaneous five-colouring",
    )
    # Rotate the complementary bearing by -120°. Its dot with site 3 is
    # -2/5 + (1 - sqrt(78))/20, strictly below -1/2.
    _require(sites[3][3] == Q(1, 6) and Q(78) > 9, "blanket rotation fails")
    print("gap: both active chords, real deletion, joint colours; orbit fails")  # noqa: T201


def _orbit_control(*, offset: bool) -> None:
    # Normalized radius-one profiles (3 q_i/5, 4/5), i=0,1; q_0·q_1=-1/2.
    a, b = Q(3, 5), Q(4, 5)
    # Each orbit is the three bearings 0,120,240. Shifting one by 60
    # introduces an antipodal cross pair instead of the correct phase lock.
    cosines = (Q(1), Q(-1, 2)) if not offset else (Q(1, 2), Q(-1))
    _require(a * a + b * b == 1, "orbit radii")
    _require(3 * b * b < 3 and 2 + a < 3, "within orbit and contacts")
    _require(
        max(3 * a * a + 2 * b * b * (1 - q) for q in cosines) == 3, "orbit phase lock"
    )


def _main() -> None:
    ap = ArgumentParser()
    ap.add_argument("--mutate", choices=("no-complement-witness", "orbit-offset"))
    args = ap.parse_args()
    _check(mutate=args.mutate == "no-complement-witness")
    _orbit_control(offset=args.mutate == "orbit-offset")
    print("orbit: compatible two-profile control")  # noqa: T201


if __name__ == "__main__":
    _main()
