"""Check exact endpoint constants and the three-circle screen."""
# ruff: noqa: INP001

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from sys import stdout


@dataclass(frozen=True)
class Q3:
    """a + b sqrt(3)."""

    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __add__(self, rhs: Q3) -> Q3:
        """Add in the (1, sqrt(3)) basis."""
        return Q3(self.a + rhs.a, self.b + rhs.b)

    def __neg__(self) -> Q3:
        """Negate both coefficients."""
        return Q3(-self.a, -self.b)

    def __sub__(self, rhs: Q3) -> Q3:
        """Subtract via negation."""
        return self + (-rhs)

    def __mul__(self, rhs: Q3) -> Q3:
        """Multiply, reducing sqrt(3)^2 to 3."""
        return Q3(self.a * rhs.a + 3 * self.b * rhs.b, self.a * rhs.b + self.b * rhs.a)

    def negative(self) -> bool:
        """Compare with zero, separating the radical before squaring."""
        if self.b == 0:
            return self.a < 0
        if self.b > 0:
            return self.a < 0 and self.a**2 > 3 * self.b**2
        return self.a <= 0 or self.a**2 < 3 * self.b**2


Vec = tuple[Q3, Q3, Q3]


def _vec(x: int, y: int, z: int, den: int = 1) -> Vec:
    return Q3(Fraction(x, den)), Q3(Fraction(y, den)), Q3(Fraction(z, den))


def _aff(u: Vec, v: Vec, a: Q3, b: Q3) -> Vec:
    return u[0] * a + v[0] * b, u[1] * a + v[1] * b, u[2] * a + v[2] * b


def _dot(u: Vec, v: Vec) -> Q3:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _cross(u: Vec, v: Vec) -> Vec:
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _require(ok: bool, reason: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(reason)


def _constants() -> None:
    q2 = Fraction(25, 1024)
    _require(Fraction(2) > (2 - Fraction(5, 8)) ** 2, "5/32 must exceed q*")
    _require(Fraction(8111, 30000) > Fraction(27, 100), "low/low large defect")
    low = (Fraction(11, 15) / Fraction(67, 50)) ** 2 - Fraction(17, 100) ** 2
    _require(low > Fraction(27, 100), "low/low small defect")
    _require(Fraction(23519, 120000) > Fraction(39, 200), "mixed large defect")
    mixed = (1 - 2 * q2) / (4 * Fraction(109, 100) ** 2) - Fraction(9, 200) ** 2
    _require(mixed > Fraction(39, 200), "mixed small defect")
    _require(6 * Fraction(5, 64) ** 2 < Fraction(24, 125) ** 2, "mixed distance")
    gap = Fraction(79, 80) - Fraction(5, 6)
    _require(gap > 0 and 6 * Fraction(1, 16) ** 2 < gap**2, "orbit low pair")
    _require(3 * Fraction(3, 5) ** 2 > 1, "cone cosine")
    _require(
        2 * q2 * Fraction(2, 5) > Fraction(1, 160) + Fraction(3, 1000),
        "orbit high pair",
    )
    _require(3 * Fraction(1, 12) ** 2 < Fraction(1, 4) ** 2, "orbit compatibility")
    _require(Fraction(14, 15) * (1 + 1 / (16 * Fraction(7, 8))) == 1, "antipodes")


def _narrow(centre: Vec, normals: tuple[Vec, Vec, Vec], limit: Fraction) -> bool:
    margins = tuple(_dot(centre, normal) for normal in normals)
    if any(margin.negative() for margin in margins):
        return False
    # Strip polygon is bounded: the three normals span the ambient space.
    volume = _dot(normals[0], _cross(normals[1], normals[2]))
    _require(volume != Q3(), "dependent normals")
    seen = False
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        ni, nj, nk = normals[i], normals[j], normals[k]
        di, dj, dk = margins[i], margins[j], margins[k]
        det = _dot(centre, _cross(ni, nj))
        _require(det != Q3(), "parallel strips")
        det2 = det * det
        for sign in (-1, 1):
            v = _aff(
                _cross(nj, centre), _cross(centre, ni), di, Q3(Fraction(sign)) * dj,
            )
            last = _dot(v, nk)
            if (dk * dk * det2 - last * last).negative():
                continue
            seen = True
            _require((_dot(v, v) - Q3(limit**2) * det2).negative(), "captured chord")
    _require(seen, "no strip vertex")
    return True


def _circles() -> int:
    h, t = Fraction(3, 20), Fraction(1, 22)
    r2 = h * h + t * t
    _require(Fraction(1, 4) + h * h < Fraction(3, 8), "circle radius")
    gap = Fraction(3, 8) - h * h
    _require(gap > 0 and Fraction(15, 121) < gap**2, "circle contacts")
    _require(2 * (Fraction(1, 4) - t * t) + 4 * r2 < 1, "inter-circle compatibility")
    _require(r2 > Fraction(5, 32) ** 2, "above cutoff")
    # First two columns of quaternion (8,11,-5,-37).
    u = _vec(-1209, -702, -734, 1579)
    v = _vec(482, -1401, 546, 1579)
    one, neg = Q3(Fraction(1)), Q3(Fraction(-1))
    _require(_dot(u, u) == _dot(v, v) == one and _dot(u, v) == Q3(), "frame")
    half, rad = Q3(Fraction(-1, 2)), Q3(Fraction(0), Fraction(1, 2))
    centres = (u, _aff(u, v, half, rad), _aff(u, v, half, -rad))
    sites = (_vec(1, 1, 1), _vec(1, -1, -1), _vec(-1, 1, -1), _vec(-1, -1, 1))
    checked = 0
    for centre in centres:
        _require(_dot(centre, centre) == one, "unit centre")
        for j, i, k, ell in ((1, 0, 2, 3), (2, 0, 1, 3), (3, 0, 1, 2)):
            normal = sites[j]
            normals = (
                _aff(normal, sites[i], one, neg),
                _aff(normal, sites[k], one, neg),
                _aff(normal, sites[ell], one, neg),
            )
            checked += _narrow(centre, normals, t / h)
    _require(checked > 0, "vacuous three-circle check")
    return checked


if __name__ == "__main__":
    _constants()
    stdout.write(f"Exact margins OK; {_circles()}/9 strip polygons all too narrow\n")
