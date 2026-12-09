"""Rational audit of the anchor and filler constants in REVIEW_REQUEST2.md."""

from fractions import Fraction as F

Vec = tuple[F, ...]
OUTER = F(151, 400)


def dot(x: Vec, y: Vec) -> F:
    return sum((a * b for a, b in zip(x, y, strict=True)), F(0))


def raw(*indices: int) -> Vec:
    return tuple(F(int(j in indices)) - F(len(indices), 5) for j in range(5))


def neg(x: Vec) -> Vec:
    return tuple(-a for a in x)


def cos_sq(x: Vec, y: Vec) -> F:
    return dot(x, y) ** 2 / (dot(x, x) * dot(y, y))


def check(ok: bool, stage: str) -> None:
    if not ok:
        raise ValueError(stage)


def main() -> None:
    lo, hi, hi_root = F(31, 100), F(1551, 5000), F(557, 1000)
    rho, delta = F(377, 1000), F(2, 25)
    check(0 < 4 - 5 * hi and (4 - 5 * hi) ** 2 < 6 < (4 - 5 * lo) ** 2, "radius")
    check(hi < hi_root**2 < F(8, 25) and F(121, 15) ** 2 > 65, "thresholds")
    check(0 < rho < OUTER < F(1, 2) and (delta + OUTER) ** 2 < lo, "filler radius")
    axis = tuple(F(t) for t in (1, -1, -1, -1, 2))
    p2, p4 = neg(raw(2)), neg(raw(4))
    mates = tuple(raw(i, 4) for i in range(4))
    anchors = (p2, p4, *mates)
    check(all(dot(p, axis) >= 0 for p in (p2, *mates)), "axial signs")
    axial_upper = F(791, 1000)
    check(
        dot(p4, axis) < 0 and cos_sq(axis, p4) == F(5, 8) < axial_upper**2,
        "axial floor",
    )
    check(
        hi + delta**2 + 2 * delta * hi_root * axial_upper < (1 - OUTER) ** 2,
        "anchor-filler gap",
    )
    for i, p in enumerate(anchors):
        for q in anchors[i + 1 :]:
            check(dot(p, q) >= 0 or cos_sq(p, q) <= F(3, 8), "anchor diameter")
    for i, p in enumerate((p4,) * 4 + (p2,)):
        q = mates[i] if i < 4 else mates[2]
        check(p[i] == max(p) and q[i] == max(q), "monochromatic pair")
        check(dot(p, q) < 0 and cos_sq(p, q) == F(3, 8), "unit pair")
    check(
        all(a + b + c == 0 for a, b, c in zip(p2, p4, mates[2], strict=True)),
        "contact centre",
    )
    for j in (1, 2, 3):
        w = neg(raw(0, j))
        check(
            dot(w, axis) == 0 and all(hi * cos_sq(w, p) < rho**2 for p in anchors),
            "balance",
        )
    w = neg(raw(0, 4))
    jw = tuple(
        t - 2 * dot(axis, w) * a / dot(axis, axis) for t, a in zip(w, axis, strict=True)
    )
    check(
        dot(axis, w) < 0 and cos_sq(axis, w) > F(1, 4) and OUTER - delta / 2 < rho,
        "fourth cap",
    )
    check(
        all(dot(w, p) <= 0 or hi * cos_sq(w, p) < rho**2 for p in anchors),
        "identity score",
    )
    for direction, anchor in ((neg(w), mates[0]), (jw, mates[0]), (neg(jw), p4)):
        check(
            dot(direction, anchor) > 0 and lo * cos_sq(direction, anchor) > rho**2,
            "exclude optimizer",
        )
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
