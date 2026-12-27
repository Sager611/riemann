#!/usr/bin/env python3
"""Rational checks for PROOF.md; no transcendental evaluation or sampled points."""

from fractions import Fraction as Q
from math import comb
from sys import stdout


class _RejectedError(ArithmeticError):
    """Inequality not certified."""


def _need(*, ok: bool) -> None:
    if not ok:
        raise _RejectedError


_LOW = (
    (6, 70, 286000, 10602, 68700, 10170, 2745, 998990, 20358, 763308),
    (7, 280, 281820, 2694, 32910, 2661, 687, 999760, 4873, 777669),
    (8, 315, 277830, 2371, 29280, 2419, 593, 999809, 4072, 802436),
)


def _low(n: int, labels: int, *values: int) -> None:
    r, loss, w, v, d, ell, delta, mu = (Q(z, 10**6) for z in values)
    size = n + 1
    ratio = Q(n * n // 4, size)
    csq = ratio / (1 + ratio)
    target = Q(".999999") ** 2
    m = target / (2 * r) - 1
    _need(ok=Q(".74") < m and m * m < csq)
    _need(ok=m * m / (1 - m * m) >= ratio * (1 - loss))
    for t in range(1, n):
        s = n - t
        a = Q(s + 1, s)
        peak = max(Q(j * (size - j), size) for j in range(t + 1))
        _need(ok=peak <= a * ratio)
        if abs(s - t) > 1:
            _need(ok=peak < a * ratio * (1 - loss))
            continue
        _need(ok=Q(t * (s + 1), size) == a * ratio and t * (t - 1) <= 6 * peak)
        for j in range(t):
            for x in (Q(0), Q(".9")):
                _need(ok=j + x * x - (j + x) ** 2 / size < peak * (1 - loss))
    b = Q(".52") * loss
    _need(ok=0 < b < Q(".1") and 2 * b - 7 * b * b > loss)
    y = 1 + ratio * (1 - loss)
    _need(ok=csq * b * b <= d * d * y and 6 * ratio * b * b <= v * v * y)
    _need(ok=loss <= w * w * (1 - loss) * y)
    g = 1 - w * w - v * v - d * d
    _need(ok=g > (1 - Q(".07") ** 2 / 2) ** 2)
    for j in {n // 2, (n + 1) // 2}:
        for k in {n // 2, (n + 1) // 2}:
            for h in range(max(0, j + k - n), min(j, k) + 1):
                if not h and j + k == n:
                    continue
                _need(
                    ok=max(0, j * k - size * h) ** 2
                    <= Q(".6") ** 2 * j * (size - j) * k * (size - k),
                )
    num = size * comb(n, n // 2) // (1 if n % 2 else 2)
    _need(ok=num == labels)
    # Strict decimal brackets on c and sqrt(1-c²), truncating outward.
    c, sine = {
        6: (Q(".75"), Q(".6614378")),
        7: (Q(".7745966"), Q(".6324555")),
        8: (Q(".8"), Q(".6")),
    }[n]
    top = c + Q("1e-7")
    _need(ok=c * c <= csq < top * top and sine * sine <= 1 - csq)
    _need(ok=r * (1 + ell**2 + 2 * top * ell) < target)
    z = (num + 1) * delta / 2
    _need(ok=0 < z < 1 and 1 - z * z / 2 + z**4 / 24 - z**6 / 720 > top)
    _need(ok=c * (1 - delta**2 / 2) + sine * (delta - delta**3 / 6) >= mu)
    dot = mu * g - 2 * d - d * d - 2 * v * w
    _need(ok=dot > 0 and 2 * r * ell * ell * (1 + dot) > 1)


_BANDS = (
    (7, Q(77, 180), Q(".412"), Q("1.05"), Q("1.81"), Q(".04")),
    (8, Q(355, 812), Q(".43"), Q("1.023"), Q("1.91"), Q(".02")),
    (
        9,
        Q(4, 9) - Q("9e-32"),
        Q(4, 9) - Q("3e-30"),
        1 + Q("1e-29"),
        2 - Q("1e-28"),
        Q("8e-30"),
    ),
)


def _frame(band: tuple[int, Q, Q, Q, Q, Q]) -> None:
    size, all_r, regular, k, bound, d = band
    gam = 1 + Q(1, size)
    _need(ok=Q(size - 2, 2 * size - 2) < all_r <= Q(size - 1, 2 * size))
    _need(ok=1 - 2 * all_r <= (1 + d) / (size + (size - 2) * d))
    _need(ok=(2 - 2 * regular) ** 2 <= 2 * size * regular / (size - 1) * (k * gam) ** 2)
    _need(
        ok=1 / (size - 2 * d) <= Q(".15") and 2 / (size * (size - 2 * d)) <= Q(".044"),
    )
    _need(ok=(1 / Q(".506") - 1) ** 2 < 1 - d)
    _need(ok=(Q(".044") + 2 * Q(".59")) / gam <= Q("1.125"))
    _need(ok=1 + Q("1.125") * d <= k and k * k * bound < 2 * (1 - Q("1e-29")) ** 2)


_ROWS = (
    (7, Q(".75"), Q("1.81"), Q("1.034"), Q("1.81")),
    (8, Q(".775"), Q("1.91"), Q("1.076"), Q("1.91")),
    (9, Q(".8"), Q("1.9999"), Q("1.1113"), Q("1.9998")),
    (9, Q(".8"), Q("1.9999"), Q("1.111"), Q("2.0002")),
)


def _intervals(size: int, c: Q, t: Q, left: Q, f: Q) -> int:
    top = 2 - Q(2, size)
    product = (size - 1) ** 2 // 4
    _need(ok=top < t and c * c >= Q(product, size + product))
    todo = [(left, top)]
    leaves = 0
    while todo:
        a, b = todo.pop()
        p = ((1 + Q(1, size) - a / 2) / 2) ** 2
        upper = (
            (1 - Q(2, size)) * b
            + 2 * (size - 1) * p
            - (t - b) ** 2 / (2 * c * c * size * size * p)
        )
        if upper < f:
            leaves += 1
            continue
        _need(ok=b - a > Q("1e-8"))
        mid = (a + b) / 2
        todo.extend(((a, mid), (mid, b)))
    return leaves


def _patch() -> None:
    eta = Q("1e-5")
    t = Q("1.9999")
    limit = 2 - Q("1e-28")
    _need(ok=limit - 8 * eta - 4 * eta**2 >= t >= Q("1.8") * Q("1.111"))
    _need(ok=Q("1.9998") + 4 * eta < limit)
    slack = Q(".000125")
    _need(ok=Q("2.0002") + 4 * eta - limit < 2 * slack)
    hi = Q("1.1113")
    _need(ok=hi * hi - 4 * ((t - hi) / Q("1.6")) ** 2 < Q(".035") ** 2)
    for u in (Q(".538"), Q(".574")):
        b = (Q(10, 9) - u) / 2
        _need(ok=Q("2.4") < 9 * b < Q("2.6") and Q(".49") < b + u / (9 * b) < Q(".51"))
        _need(ok=9 * b * b < Q(10, 9))
    _need(ok=slack < Q(".0003") * (Q(".49") - eta))
    _need(ok=2 * Q("2.6") * Q(".0003") < Q(".0032") * Q(".49"))
    _need(ok=Q(".0047") < Q("4.5") * Q(".0011"))
    _need(ok=(Q(".49") - Q(".0032")) / Q(".502") > Q(".95"))
    _need(ok=Q(".511") / Q(".498") < Q("1.05") and Q(".0032") / Q(".498") < Q(".01"))
    _need(ok=2 * Q(".498") ** 2 * Q("1e-27") > 2 - limit)


def _flow(rate: Q) -> None:
    h = Q("1e-6")
    # Absolute majorants of the four nonconstant coefficients.
    coeff = [Q(3), Q("4.5"), Q("13.5"), Q(38)]
    _need(ok=Q(3, 8) * 3**4 + 7 < coeff[-1])
    _need(ok=sum(v * h**i for i, v in enumerate(coeff)) < Q(4))
    tail = sum(
        v * w * h ** (i + j - 3)
        for i, v in enumerate(coeff)
        for j, w in enumerate(coeff)
        if i + j >= len(coeff) - 1
    )
    _need(ok=tail < Q(351) and h**4 * (2 * rate - tail * h) > Q("1e-27"))
    _need(ok=126 * Q(1, 21) == Q(6) and 2 * (3 - Q(1, 21)) < Q(6))
    for row in ((3, -1, -1, -1, 0), (1, -1, 0, 0, 0), (0,) * 5):
        gain = Q(sum(x * x for x in row) ** 2, 4) - Q(sum(x**4 for x in row), 2)
        div = (3 if row[0] == coeff[0] else 0) - Q(1, 21)
        _need(ok=sum(row) == 0 and 2 * (5 * rate + div) + gain + 20 * tail * h < 0)


if __name__ == "__main__":
    for data in _LOW:
        _low(*data)
    for band in _BANDS:
        _frame(band)
    counts = [_intervals(*row) for row in _ROWS]
    _patch()
    _flow(Q(1, 210))
    stdout.write(f"low, frame, patch, flow passed; closed interval leaves: {counts}\n")
    for test in (
        lambda: _low(6, 69, *_LOW[0][2:]),
        lambda: _low(7, 280, 282000, *_LOW[1][3:]),
        lambda: _frame((*_BANDS[2][:-1], Q("1e-28"))),
        lambda: _intervals(*_ROWS[2][:-1], Q("1.999")),
        lambda: _flow(Q(0)),
        lambda: _flow(Q(1, 100)),
    ):
        try:
            test()
        except _RejectedError:
            continue
        raise RuntimeError(test)
    stdout.write("six scalar mutations rejected\n")
