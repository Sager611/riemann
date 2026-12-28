#!/usr/bin/env python3
"""Independent Lipschitz certificate for the 19-site 1+2+3 obstruction."""

from __future__ import annotations

from fractions import Fraction
from math import isqrt
from pathlib import Path
from sys import stdout
from typing import TYPE_CHECKING, Self

if TYPE_CHECKING:
    from types import TracebackType

    class _Sat:
        def __enter__(self) -> Self:
            """Open solver."""
            ...

        def __exit__(
            self,
            typ: type[BaseException] | None,
            err: BaseException | None,
            tb: TracebackType | None,
        ) -> None:
            """Close solver."""
            ...

        def add_clause(self, row: list[int]) -> None: ...
        def solve(self) -> bool: ...
else:
    from pysat.solvers import Glucose4 as _Sat

_DIM = 5
_N = 19
_S = 10**14
_THREE = 3
_ORDER = 12
_K = 6
_LIMIT = 2000
_HALF = Fraction(1, 2)
Row = tuple[int, ...]
Vec = tuple[int, int, int, int, int]


class _InvalidError(ArithmeticError):
    """Certificate rejected."""


def _check(*, ok: bool) -> None:
    if not ok:
        raise _InvalidError


def _sqrt(p: Fraction) -> int:
    return isqrt(p.numerator * _S**2 // p.denominator)


# All evaluations below keep the 2D tangent component of the sphere in a local
# coordinate system. Arithmetic is integer, floor fixed point.
_ROOT = isqrt(3 * _S**2) // 2
_TRI = (_S, -_S // 2, -_S // 2)
_SIN = (0, _ROOT, -_ROOT)


def _ray(row: Row, rad: Fraction) -> tuple[Vec, int]:
    j, cap, sig, *v = row
    _check(
        ok=0 <= j < _THREE and cap in (-1, j) and max(map(abs, v)) <= 10**9,
    )
    s = _HALF / rad - 1
    if cap == -1:
        s = min(s, Fraction(sig, 10**9))
    _check(ok=0 <= s <= Fraction(7, 10))
    c, h = _TRI[j], _SIN[j]
    q = ((c * v[1] - h * v[0]) * 10**5 // _S, *[t * 10**5 for t in v[2:]])
    n = sum(t * t for t in q)
    _check(ok=_S**2 // 2 < n < 2 * _S**2)
    a = int(s * _S)
    b = _sqrt((1 - s * s) * _S**2 / n)
    y, t, p, w = (b * k // _S for k in q)
    return ((-c * a - h * y) // _S, (c * y - h * a) // _S, t, p, w), abs(y)


def _action(y: Vec, g: int) -> Vec:
    a, b, c, d, e = y
    if g & 1:
        c = -c
    if g & 2:
        e = -e
    k = g >> 2
    return a, b, c, (_TRI[k] * d - _SIN[k] * e) // _S, (_SIN[k] * d + _TRI[k] * e) // _S


def _impossible(edges: list[Row]) -> bool:
    with _Sat() as sat:
        for i in range(_N):
            sat.add_clause([6 * i + j + 1 for j in range(6)])
        for i, a, j, b, g in edges:
            _check(
                ok=0 <= i < _N
                and 0 <= j < _N + 3
                and 0 <= g < _ORDER
                and 0 <= a < _K
                and 0 <= b < _K,
            )
            # Label permutation from generators, no modular formula.
            label = b
            if g & 1:
                label = (0, 2, 1, 3, 4, 5)[label]
            if g & 2:
                label = (0, 1, 2, 3, 5, 4)[label]
            for _ in range(g >> 2):
                label = (0, 1, 2, 4, 5, 3)[label]
            _check(ok=label == a)
            if j >= _N:
                _check(ok=j == _N + (0, 1, 1, 2, 2, 2)[a])
                sat.add_clause([-6 * i - a - 1])
            else:
                sat.add_clause([-6 * i - a - 1, -6 * j - b - 1])
        return not sat.solve()


def _verify(
    rows: list[Row],
    edges: list[Row],
    lo: Fraction,
    hi: Fraction,
    target: Fraction,
) -> int:
    strict = target == 1
    _check(ok=lo < hi and target <= 1 and len(rows) == _N)
    pairs = {(i, j, h) for i, _, j, _, h in edges if j < _N}
    for i, _, j, _, _ in edges:
        if j >= _N:
            tag, cap, sig = rows[i][:3]
            _check(
                ok=tag == j - _N
                and (
                    cap == tag
                    or (not strict and 2 * lo * (1 + Fraction(sig, 10**9)) > target**2)
                ),
            )
    leaves = 0
    queue = [(lo, hi)]
    while queue:
        lo0, r = queue.pop()
        mid = (lo0 + r) / 2
        # The projection onto p_j is automatic. Remaining contact projections
        # hold if M+a/2≥√3/2*|y|; check over the whole interval at r.
        for row in rows:
            _, y = _ray(row, r)
            m = _HALF / r - 1
            if row[1] < 0:
                a = min(m, Fraction(row[2], 10**9))
                _check(ok=m + a / 2 > Fraction(_ROOT * y, _S**2) + Fraction(1, 10**9))
        x = [_ray(row, mid)[0] for row in rows]
        margin = min(
            sum((u - v) ** 2 for u, v in zip(x[i], _action(x[j], g), strict=True))
            for i, j, g in pairs
        )
        if mid * margin / _S**2 > target**2 + 8 * (r - lo0) + Fraction(1, 10**9):
            leaves += 1
            _check(ok=leaves <= _LIMIT)
        else:
            _check(ok=r - lo0 > Fraction(1, 10**10))
            queue.extend(((lo0, mid), (mid, r)))
    return leaves


def main() -> None:
    """Check all radius blocks, then reject weakened evidence."""
    records = [
        tuple(map(int, s.split()))
        for s in Path("points19.dat").read_text().splitlines()
    ]
    edges = [
        tuple(map(int, s.split())) for s in Path("cedges.dat").read_text().splitlines()
    ]
    _check(ok=_impossible(edges))
    headers = [i for i, v in enumerate(records) if len(v) == 1]
    left = [Fraction(records[j][0], 10**5) for j in headers]
    _check(ok=left[0] == Fraction(295, 1000) and Fraction(3012, 10000) in left)
    count = 0
    for i, j in enumerate(headers):
        row = records[j + 1 : j + 1 + _N]
        stop = left[i + 1] if i + 1 < len(headers) else Fraction(1, 3)
        goal = Fraction(1) if left[i] >= Fraction(3012, 10000) else Fraction(99, 100)
        count += _verify(row, edges, left[i], stop, goal)
    stdout.write(f"independent finite UNSAT; {count} Lipschitz leaves\n")
    _check(ok=not _impossible([e for e in edges if e[2] < _N]))
    for trial in (Fraction(".991"), Fraction(1)):
        try:
            _verify(records[1:20], edges, left[0], left[1], trial)
        except _InvalidError:
            continue
        raise RuntimeError(trial)
    stdout.write("three damaged checks rejected\n")


if __name__ == "__main__":
    main()
