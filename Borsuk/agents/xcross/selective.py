"""Exact 12-point counterexample to requiring a deep-only short-edge cover."""

# ruff: noqa: INP001
from itertools import combinations
from sys import stdout

from check import LAMBDA, R1, T2, _d2, _need

type Row = tuple[int, int, int, int]

SCALE = 10**8
# Coefficients in (p0,p1,f0,f1)/SCALE; plane Gram diag 1/3, off-diag -1/6.
# Representatives of Z, X, Y. Each orbit also includes both 120 degree turns.
POLE: Row = (1000, 0, 99950000, 0)
DEEP: Row = (77289289, -8223388, -33485976, 32978048)
SHALLOW: Row = (-26509265, 44685484, -69362708, -84656354)
N = 3


def _orbit(p: Row) -> tuple[Row, Row, Row]:
    a, b, c, d = p
    return p, (-b, a - b, -d, c - d), (b - a, -a, d - c, -c)


def _sq(a: int, b: int) -> int:
    return a * a - a * b + b * b


def _dist2(x: Row, y: Row) -> int:
    a, b, c, d = (a - b for a, b in zip(x, y, strict=True))
    return _sq(a, b) + _sq(c, d)


def _short(x: Row, y: Row) -> bool:
    a, b = x[2:]
    c, d = y[2:]
    dot2 = 2 * a * c + 2 * b * d - a * d - b * c  # twice the scaled dot
    return dot2 >= 0 or dot2**2 <= 4 * LAMBDA**2 * _sq(a, b) * _sq(c, d)


def _check(pole: Row = POLE) -> None:
    contacts = _orbit((SCALE, 0, 0, 0))
    z, x, y = _orbit(pole), _orbit(DEEP), _orbit(SHALLOW)
    pts = contacts + z + x + y
    _need(len(set(pts)) == len(pts), "distinct points")
    r = SCALE**2
    den = 3 * r
    _need(all(_dist2(p, (0, 0, 0, 0)) <= r for p in pts), "circumball")
    _need(_dist2(contacts[0], contacts[1]) == den, "unit diameter witness")
    _need(all(_dist2(p, q) <= den for p, q in combinations(pts, 2)), "diameter")
    _need(all(16 * _sq(p[2], p[3]) > den for p in z + x + y), "patch depth")

    for i in range(N):
        j = (i + 1) % N
        for p, owner in ((z[i], i), (x[i], i), (y[i], j)):
            ds = [_dist2(p, q) for q in contacts]
            _need(all(ds[k] > ds[owner] for k in range(N) if k != owner), "owner")
        for p, is_deep in ((z[i], False), (x[i], True), (y[i], False)):
            _need((_sq(p[0], p[1]) >= _d2(R1) * den) == is_deep, "deep/shallow")
        for p, q in ((z[i], x[i]), (z[j], y[i]), (x[i], y[i]), (z[i], z[j])):
            _need(_dist2(p, q) >= T2 * den, "required far edge")
        _need(_short(x[i], y[i]), "short cross edge")

    # This V2 colouring covers short edges when shallow endpoints are allowed.
    own = (0, 1, 2, 0, 1, 2, 1, 2, 0)
    colours = (0, 3, 4, 4, 1, 2, 1, 3, 4)
    shared = (3, 4)
    _need(all(c == own[i] or c in shared for i, c in enumerate(colours)), "lists")
    for (p, c), (q, e) in combinations(zip(z + x + y, colours, strict=True), 2):
        far = _dist2(p, q) >= T2 * den
        _need(c != e or not far, "explicit V2 colouring")
        _need(not (c in shared and e in shared and far and _short(p, q)), "short cover")
    stdout.write("Deep-only cover fails; V2 with short edges covered verified\n")


if __name__ == "__main__":
    _check()
