"""Independently enclose every squared distance of the scaled geometric ladder."""

# ruff: noqa: INP001
from itertools import combinations
from sys import argv, stdout

from flint import arb, ctx
from ordered_phase import _ladder, _require

Point = tuple[arb, arb, arb, arb]


def _point(w: arb, p: arb, x: arb, y: arb) -> Point:
    return x * w.cos(), x * w.sin(), y * p.cos(), y * p.sin()


def _d(x: Point, y: Point) -> arb:
    return sum(((u - v) ** 2 for u, v in zip(x, y, strict=True)), arb(0))


def _replay(m: int, num: int, den: int, *, mutate: bool) -> None:
    pi = arb.pi()
    r, t = arb(num) / den, (arb(999) / 1000) ** 2
    r0 = r.sqrt()
    pitch, omega = 2 * pi / 3, 5 * pi / 6
    tau = pi / (360000 * (m + 1))
    g = (1 - 1 / (2 * r)).acos()
    _require("contact gap chart", ok=pitch < g < 3 * pi / 4)
    contacts = tuple(_point(w, arb(0), r0, arb(0)) for w in (arb(0), g, 2 * pitch))
    rho = 1 / (pitch - tau).sin()
    h = t / (2 * (1 - omega.cos()) + 2 * rho * (1 - (pitch - tau).cos()))
    xi = (omega.cos() + rho * ((pitch - tau).cos() - (pitch + tau).cos())).acos()
    a, b = -pi / 12, 3 * pi / 4
    stretch = 1 + tau.sin() ** 2 / 100
    shallow, deep = (h * stretch).sqrt(), (rho * h * stretch).sqrt()
    pts: list[Point] = []
    for j in range(1, m + 1):
        s, v = j * tau, (j - 1) * tau
        if j % 2:
            u = b - 2 * tau - 2 * v
            pts.extend(
                (
                    _point(a - 2 * s, s, shallow, deep),
                    _point(
                        u + (tau if mutate and j == 1 else 0), pitch + v, shallow, deep
                    ),
                )
            )
        else:
            pts.extend(
                (
                    _point(b + 2 * s, s, shallow, deep),
                    _point(a + 2 * tau + 2 * v, pitch + v, shallow, deep),
                )
            )
    pts.extend(
        (
            _point(b - 2 * tau - xi, 2 * pitch + tau, shallow, deep),
            _point(a - 2 * m * tau + xi, 2 * pitch + (m - 1) * tau, shallow, deep),
        )
    )
    case = _ladder(m)
    for p, (owner, _) in zip(pts, case.rows, strict=True):
        _require(
            "depth or ball",
            ok=(p[2] ** 2 + p[3] ** 2) > arb(1) / 16
            and sum((x**2 for x in p), arb(0)) < r,
        )
        lengths = tuple(_d(p, q) for q in contacts)
        _require(
            "actual lists / ownership",
            ok=all(d < t for d in lengths)
            and all(lengths[owner] < d for i, d in enumerate(lengths) if i != owner),
        )
    expected = set(case.edges)
    for i, j in combinations(range(len(pts)), 2):
        val = _d(pts[i], pts[j])
        _require(f"distance cap {i} {j}", ok=arb(0) < val < arb(1))
        _require(
            f"threshold graph {i} {j}", ok=val > t if (i, j) in expected else val < t
        )
    _require("contact cap", ok=all(_d(contacts[k], contacts[2]) < 1 for k in (0, 1)))
    _require("unit contact enclosure", ok=_d(contacts[0], contacts[1]).contains(1))
    stdout.write(f"m={m}, r={num}/{den}: all distances, owners, lists enclosed\n")


def main() -> None:
    """Replay representative sizes with exact directed arithmetic."""
    ctx.prec = 128
    if "--mutate" in argv:
        _replay(3, 773, 2500, mutate=True)
        return
    for m, num, den in ((3, 773, 2500), (17, 3249, 10000), (65, 226000, 679999)):
        _replay(m, num, den, mutate=False)


if __name__ == "__main__":
    main()
