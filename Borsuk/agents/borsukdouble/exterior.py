"""Exact rational certificate for the shallow same-owner wall."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt

R0, R1 = Q(1521, 5000), Q(1, 3)
K = Q(19, 20)
T2 = Q(199, 200)
NR, NS = 8, 48


def _require(ok: bool, what: str) -> None:  # noqa: FBT001
    if not ok:
        raise SystemExit(what)


def _root_lo(x: Q) -> Q:
    scale = 10_000
    return Q(isqrt((x.numerator * scale**2) // x.denominator), scale)


def _check(shallow2: Q) -> None:
    boxes = 0
    for i in range(NR):
        r_left, r_right = (R0 + (R1 - R0) * j / NR for j in (i, i + 1))
        c = 1 / (2 * r_left) - 1
        m = 1 - 2 * c**2
        _require(0 <= m < K and c >= Q(1, 2), "contact bounds")
        for j in range(NS):
            lo, hi = Q(j, 3 * NS), min(r_right, Q(j + 1, 3 * NS))
            if hi < lo:
                continue
            d = (1 - lo) / (2 * r_left) - Q(1, 2)
            u = _root_lo(max(Q(0), (lo - shallow2) / r_right))
            e = min(Q(1), d / K, (d - m * u) / (K - m))
            gap = T2 - r_right - hi
            _require(
                e >= 0
                and gap > 0
                and 4 * r_right * (c**2 * r_right * e**2 + shallow2) < gap**2,
                f"unsafe wall: box {(i, j)}",
            )
            boxes += 1
    _require(boxes == 372, "coverage count")
    print(f"wall: {boxes} boxes, squared diameter < {T2}")  # noqa: T201


def _main() -> None:
    ap = ArgumentParser()
    ap.add_argument("--mutate", choices=("deep",))
    args = ap.parse_args()
    _check(Q(1, 9) if args.mutate == "deep" else Q(1, 16))


if __name__ == "__main__":
    _main()
