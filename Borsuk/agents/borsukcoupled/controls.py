"""Exact rational leaves and projected-kernel controls."""

from fractions import Fraction

rat = Fraction

type Edge = tuple[str, str]


def _need(name: str, *, ok: bool) -> None:
    if not ok:
        raise AssertionError(name)


def _geometry() -> None:
    c0, c1, q = rat(2, 25), rat(57, 400), rat(8, 25)
    a2, b1 = rat(255, 256**2), rat(127, 256)
    _need("slopes", ok=a2 + b1**2 == rat(1, 4) and a2 < rat(1, 16) ** 2)
    _need("actual circle match", ok=(c1 - c0) ** 2 + rat(1, 2) + b1 == 1)
    _need("whole-circle lender", ok=(c1 - c0) ** 2 / 4 + rat(767, 1024) == rat(3, 4))
    _need("lender bounds", ok=rat(86, 100) ** 2 < rat(767, 1024) < rat(87, 100) ** 2)
    _need("circle norms", ok=rat(1, 4) + c1**2 + q**2 < rat(3, 8))
    _need("lender norm", ok=((c0 + c1) / 2) ** 2 + rat(11, 20) ** 2 < rat(3, 8))
    _need("contact radius", ok=rat(3, 5) ** 2 < rat(3, 8) < rat(5, 8) ** 2)
    _need("contact planar norm", ok=rat(1, 3) < rat(3, 5) ** 2)
    _need("strict nearest", ok=4 * c0 * rat(3, 5) / 3 > rat(3, 5) / 16)
    _need(
        "contact distances",
        ok=rat(3, 4) + 2 * (c1 * rat(5, 8) / 3 + rat(3, 5) / 16) < 1,
    )
    _need("positive-axis obstruction for every roll", ok=2 * q**2 > rat(3, 16))
    d = rat(1, 6) + rat(11, 32)
    _need("arc supports", ok=rat(1, 4) + rat(1, 20) ** 2 + rat(11, 32) ** 2 < rat(3, 8))
    _need(
        "strict dedicated endpoint",
        ok=d > rat(1, 2) and (d / 2) ** 2 > 2 * rat(1, 6) ** 2,
    )
    _need("actual endpoint return", ok=d**2 + (1 - (2 * d**2 - 1)) / 2 == 1)
    a = rat(1, 6)
    b2 = rat(1, 4) - a**2
    _need("seam endpoint", ok=2 * a**2 == b2 / 4)
    _need("limit matching", ok=4 * a**2 + rat(1, 2) + 2 * (b2 - a**2) == 1)
    _need("limit contact distances", ok=rat(5, 18) + rat(3, 8) + 2 * rat(5, 8) * a < 1)
    _need("uniform cutoff", ok=rat(8, 9) < rat(997, 1000) < rat(499, 500))


def _extensions(
    pins: set[str],
    cc: set[Edge],
    cross_c: set[Edge],
    cross_d: set[Edge],
    signs: tuple[set[str], set[str]],
) -> bool:
    exterior_c, exterior_d = signs
    forced_c = pins | {p for p, h in cross_d if h in exterior_d}
    forced_d = {p for p, h in cross_c if h in exterior_c}
    return not (forced_c & forced_d) and not any(
        x in forced_c and y in forced_c for x, y in cc
    )


def _kernel() -> None:
    cc = {("p", "z")}
    c = {("p", "j")}
    d = {("p", "i"), ("z", "k")}
    _need("mixed passage", ok=not _extensions(set(), cc, c, d, ({"j"}, {"i"})))
    _need(
        "length-three passage",
        ok=not _extensions(set(), cc, c, d, (set(), {"i", "k"})),
    )
    _need("pin reaches exterior", ok=not _extensions({"z"}, cc, c, d, (set(), {"i"})))
    _need("exterior reaches pin", ok=not _extensions({"p"}, cc, c, d, ({"j"}, set())))
    _need("core-only failure", ok=not _extensions({"p", "z"}, cc, c, d, (set(), set())))
    _need("actual joint choice", ok=_extensions(set(), cc, c, d, ({"j"}, {"k"})))


if __name__ == "__main__":
    _geometry()
    _kernel()
