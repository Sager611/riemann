"""Exact all-direction check for one chosen extra borrower on the finite chain."""

# ruff: noqa: D103, INP001, PLR2004, T201
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt

from check import CHAIN, H, Vec, dot, make_chain, require, sq, verify_extension
from frame_replay import EDGES, Quat, check_fan, dedicated, fan, winners

S = 10**6
R2 = 3 * S // 8
RU = isqrt(R2 * S) + 1
FANS: tuple[Quat, ...] = (
    (6, -5, -2, 7),
    (4, -3, 0, -5),
    (-3, 5, 0, -3),
    (7, 4, 1, -7),
    (0, -8, -2, -4),
    (3, -5, -8, 4),
    (-5, 4, -3, -6),
    (-4, 3, -8, -2),
    (6, -5, 1, -6),
    (-3, 7, 0, 7),
    (4, -4, 0, 3),
    (1, -20, -4, -10),
    (1, -21, -6, -9),
    (3, 1, -7, 2),
    (-90, 60, 83, -95),
)
# Upper bounds on mean transverse dot with the unit direction, in thousandths.
CAPS = {
    1: -33,
    2: 86,
    4: 69,
    5: 25,
    8: 19,
    9: -221,
    10: 25,
    16: 2,
    17: 13,
    18: 13,
    20: 20,
    21: 11,
    24: -225,
    26: -173,
    32: -42,
    33: -242,
    36: -25,
    37: -161,
    40: -172,
    41: -252,
}
type Range = tuple[int, int]
type Box = tuple[Range, ...]
type Row = tuple[int, ...]
type Recipe = tuple[Row, ...]
type Cut = tuple[Box, int]
type Mean = tuple[Vec, Q]


def ceiling(x: Q) -> int:
    return -(-x.numerator // x.denominator)


def root_up(x: Q) -> int:
    return isqrt(x.numerator // x.denominator) + 1


def submask(a: int, b: int) -> bool:
    return a & b == a


def means(points: tuple[Vec, ...]) -> dict[int, Mean]:
    result: dict[int, Mean] = {}
    impossible: list[int] = []
    for i in range(1, 1 << len(points)):
        rows = tuple(x for k, x in enumerate(points) if i & (1 << k))
        n = len(rows)
        centre = tuple(sum(v, Q(0)) / n for v in zip(*rows, strict=True))
        avg = sum(map(sq, rows), Q(0)) / n
        missing = 1 - Q(3, 8) - avg
        if missing > 0 and missing**2 > Q(3, 2) * sq(centre):
            impossible.append(i)
        result[i] = (centre, avg)
    return {
        i: data
        for i, data in result.items()
        if not any(submask(j, i) for j in impossible)
    }


def split(box: Box) -> tuple[Box, Box]:
    i = max(range(len(box)), key=lambda j: box[j][1] - box[j][0])
    lo, hi = box[i]
    require(hi - lo > 1, f"unresolved box: {box}")
    mid = (lo + hi) // 2
    return (*box[:i], (lo, mid), *box[i + 1 :]), (*box[:i], (mid, hi), *box[i + 1 :])


def certify_cap(mask: int, mean: Mean, cap: int) -> int:
    centre, avg = mean
    nr = ceiling(avg * S)
    w = centre[:3]
    aw = root_up(4 * sq(w) * S * S)
    bw = root_up(min(dot(w, h) for h in H) ** 2 * S * S / 2)
    stack: list[Box] = [((0, R2), (5 * S // 32, RU))]
    seen = 0
    while stack:
        box = stack.pop()
        seen += 1
        require(seen <= 70_000, f"radial cap node limit at mask {mask}")
        (dl, dh), (hl, hh) = box
        room = (R2 - dl) * S - hl * hl
        if room < 0 or S * S + 4 * dl * S - 2 * dl * dl > 12 * RU * hh:
            continue
        lhs = (nr + R2 - dl - S) * S + min(aw * (isqrt(room) + 1), bw * (S + 4 * dh))
        if lhs <= 2 * (hl if cap >= 0 else hh) * cap:
            continue
        require(max(dh - dl, hh - hl) > 1, f"unresolved radial cap: mask {mask}, {box}")
        stack.extend(split(box))
    return seen


def recipes(
    points: tuple[Vec, ...],
    masks: tuple[int, ...],
    *,
    mutate: bool,
) -> dict[int, list[Recipe]]:
    out: dict[int, list[Recipe]] = {m: [] for m in masks}
    for q in FANS[:1] if mutate else FANS:
        f = fan(q)
        check_fan(f)
        w = winners(points, f)
        require(
            dedicated(w) and all(len(row) == 1 for row in w),
            f"not wholly dedicated: {q}",
        )
        scale = sum(v * v for v in q)
        n = tuple(tuple(int(scale * x) for x in g) for g in f)
        require(
            all(
                Q(x, scale) == y
                for r, g in zip(n, f, strict=True)
                for x, y in zip(r, g, strict=True)
            ),
            "not exact fan numerators",
        )
        for mask, dest in out.items():
            bad = {0} | {v[0] for i, v in enumerate(w) if mask & (1 << i)}
            dest.extend(
                tuple(
                    tuple(x - y for x, y in zip(n[j], n[k], strict=True))
                    for k in sorted(bad)
                )
                for j in range(4)
                if j not in bad
            )
    return out


def linear_low(row: Row, box: Box) -> int:
    return sum(a * (lo if a >= 0 else hi) for a, (lo, hi) in zip(row, box, strict=True))


def too_close(box: Box, cuts: tuple[Cut, ...]) -> bool:
    max_len = isqrt(sum(max(lo * lo, hi * hi) for lo, hi in box)) + 1
    min_sq = sum(0 if lo <= 0 <= hi else min(lo * lo, hi * hi) for lo, hi in box)
    min_len = isqrt(min_sq)
    for row, k in cuts:
        t = sum(
            min(a * lo, a * hi, b * lo, b * hi)
            for (a, b), (lo, hi) in zip(row, box, strict=True)
        )
        if t > k * (max_len if k >= 0 else min_len):
            return True
    return False


def certify_dirs(mask: int, plans: list[Recipe], cuts: tuple[Cut, ...]) -> int:
    stack: list[Box] = [
        tuple((sgn * S, sgn * S) if j == i else (-S, S) for j in range(3))
        for i in range(3)
        for sgn in (-1, 1)
    ]
    seen = 0
    while stack:
        box = stack.pop()
        seen += 1
        require(seen <= 200_000, f"direction node limit at mask {mask}")
        if too_close(box, cuts) or any(
            all(linear_low(row, box) > 0 for row in plan) for plan in plans
        ):
            continue
        require(
            max(hi - lo for lo, hi in box) > 64,
            f"unresolved direction: mask {mask}, {box}",
        )
        stack.extend(split(box))
    return seen


def main() -> None:
    p = ArgumentParser()
    p.add_argument("--mutate", action="store_true", help="retain just one frame")
    args = p.parse_args()
    points = make_chain(CHAIN, shorten=False)
    verify_extension(points, EDGES)
    masks = means(points)
    require(masks.keys() == CAPS.keys(), f"unexpected live masks {tuple(masks)}")
    scaled = {i: k * 1000 for i, k in CAPS.items()}
    cap_nodes = sum(certify_cap(i, data, scaled[i]) for i, data in masks.items())
    cut = {
        i: (tuple((x * S // 1, ceiling(x * S)) for x in m[3:]), scaled[i])
        for i, (m, _) in masks.items()
    }
    plans = recipes(points, (0, *masks), mutate=args.mutate)
    direction_nodes = sum(
        certify_dirs(i, rp, tuple(c for j, c in cut.items() if submask(j, i)))
        for i, rp in plans.items()
    )
    print(
        f"Exact one-hub screen: {cap_nodes} radial nodes; "
        f"{direction_nodes} direction nodes; {len(plans)} masks",
    )


if __name__ == "__main__":
    main()
