"""Closed-box check for the coupled two-gap cut with half a degree of slack."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from sys import stdout

from chain_check import (
    HALF,
    R1,
    SQRT3HALF,
    T2,
    TWO,
    I,
    L,
    O,
    Q,
    S,
    Z,
    _sin,
    _slices,
)

R2 = Q(226000, 679999)
HMAX = Q(1, 10)
ETA_SIN = Q(22, 2520)
PMAX = Q(499, 500)
DEPTH = I(L.lo, Q(13, 25).hi)
LIMIT = 50_000


def _need(ok: bool, msg: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(msg)


def point(a: int) -> I:
    """Represent a dyadic endpoint exactly."""
    return I(a, a)


def _g_data(r: I, phase: I) -> tuple[I, I, I, I]:
    c = O / (TWO * r) - O
    xg, xj = O - TWO * c.sq(), ((O - c) * HALF).sqrt()
    return c, xg, xj, (O - phase) * xg + phase * xj


def _loss(r: I, phase: I, *, derivative: bool = False) -> I:
    c, _, xj, x = _g_data(r, phase)
    sc, sx = _sin(c), _sin(x)
    cm, sm = c * x - sc * sx, c * sx + sc * x
    v = r - L.sq()
    length = (r * v).sqrt()
    p = (O - TWO * r) / (TWO * length)
    cp, sp = O - TWO * p.sq(), TWO * p * _sin(p)
    ce = cm * cp + sm * sp
    if not derivative:
        return (TWO * v * ce - T2 + TWO * r) / (TWO * L.sq())
    se = sm * cp - cm * sp
    dc = Z - O / (TWO * r.sq())
    dx = (O - phase) * (Z - Q(4) * c * dc) - phase * dc / (Q(4) * xj)
    dp = Z - O / length - p * (HALF / r + HALF / v)
    de = Z - dc / sc - dx / sx - TWO * dp / _sin(p)
    return TWO + TWO * ce - TWO * v * se * de


@lru_cache(maxsize=4096)
def _angles(r: I, phase: I) -> tuple[I, I, I, I]:
    """Enclose cos g, the half-angle cosine and sine, and the match loss."""
    _, _, _, left = _g_data(r, point(phase.lo))
    _, _, _, right = _g_data(r, point(phase.hi))
    x = I(left.lo, right.hi)
    h = _loss(point(r.lo), point(phase.hi))
    use = point(max(0, h.hi) + ETA_SIN.hi)
    _need(use.hi <= HMAX.hi, "local match loss not below 1/10")
    return Z - x, ((O - x) * HALF).sqrt(), ((O + x) * HALF).sqrt(), use


def _global() -> None:
    # h increases in phase. Below 1/10 the unclamped numerator is negative;
    # above 1/10 its radius derivative is negative.
    cut = Q(1, 10)
    phases = _slices(cut, O)[::4]
    idx = tuple(I(p.lo, q.lo) for p, q in zip(phases, (*phases[1:], O), strict=True))
    for r in _slices(R1, R2):
        _need(_loss(r, cut).hi < 0, "initial phase loss is not zero")
        deriv_bound = all(_loss(r, t, derivative=True).hi < 0 for t in idx)
        _need(deriv_bound, "radius derivative")
    _need(_loss(point(R1.lo), O).hi + ETA_SIN.hi < HMAX.lo, "global match loss")


@lru_cache(maxsize=512)
def _inner_data(r: I) -> tuple[I, I, I, I, I]:
    k = (O - TWO * r) / (TWO * r.sqrt())
    c = (r - L.sq()).sqrt()
    a2 = r - k.sq()
    return k, c, a2.sqrt(), (a2 - L.sq()).sqrt(), point((k / c).hi)


def _outer(r: I, s: I, a: I) -> tuple[I, I, I] | None:
    p = (O - r - s) / (TWO * r.sqrt() * a)
    if p.lo > PMAX.hi:
        return None
    return s, a, point(min(p.hi, PMAX.hi))


def _outer_angle(
    r: I,
    b: I,
    o: tuple[I, I, I],
    h: I,
) -> tuple[I, I, I, I] | None:
    s, a, p = o
    k, c, arc, base, pin = _inner_data(r)
    big_k, big_h = (T2 - r - s) / (TWO * a), h * b / a
    lo = ((big_k - big_h * L) / c).lo
    if lo > S:
        return None
    q = point(max(0, lo))
    c0 = point(max(0, (q * _sin(pin) - _sin(q) * pin).lo))
    if (big_h * base).hi <= (L * c0).lo:
        return s, a, c0, p
    rad = r * (O + big_h.sq()) - big_k.sq()
    if rad.hi < 0:
        return None
    u = ((big_k * k + arc * rad.sqrt()) / r).hi
    cc = point(_sin(point(min(S, u))).lo)
    return s, a, cc, p


def _one_forbidden(cg: I, data: tuple[I, I, I, I]) -> bool:
    _, _, c, p = data
    return (c * _sin(p) - p * _sin(c)).lo > cg.hi


def _curve(t: I, intercept: I) -> I:
    return intercept - Q(19, 50) * t - Q(6, 5) * t.sq()


def _floor(b: I) -> I:
    t = b - L
    u = t - Q(3, 20)
    return (
        Q(89, 200)
        - Q(21, 50) * t
        - Q(9, 10) * t.sq()
        + Q(29, 200) * I(max(0, u.lo), max(0, u.hi))
    )


def _discard(box: tuple[I, ...], intercept: I) -> bool:  # noqa: PLR0911
    r, phase, b = box
    cg, ch, sh, h = _angles(r, phase)
    bl, br = point(b.lo), point(b.hi)
    al, ar = _floor(bl), _floor(br)
    a0, top = I(ar.lo, al.hi), (r - b.sq()).sqrt()
    sl, sr = al.sq() + bl.sq(), ar.sq() + br.sq()
    s0 = I(sl.lo, sr.hi)
    if top.hi <= L.lo:
        return True
    a = I(min(a0.lo, top.lo), min(a0.hi, top.hi))
    sat = _outer(r, I(min(s0.lo, r.lo), min(s0.hi, r.hi)), a)
    aa = None if sat is None else _outer_angle(r, b, sat, h)
    if aa is not None and not _one_forbidden(cg, aa):
        return False
    if a0.lo >= top.hi:
        return True
    t = b - L
    bound = _curve(bl - L, intercept).hi
    u = t - Q(3, 20)
    available = (
        Q(89, 200)
        - intercept
        - Q(1, 25) * t
        + Q(3, 10) * t.sq()
        + Q(29, 200) * I(max(0, u.lo), max(0, u.hi))
    )
    k0 = (O - r - s0) / (TWO * r.sqrt())
    p = k0 / a0
    p0 = I(max(0, min(S, p.lo)), max(0, min(S, p.hi)))
    # min_{p in interval} cos(arcsin p-g/2) is at an endpoint.
    if any(
        (a0 * (O - _sin(p) * ch - p * sh)).hi > available.lo
        for p in (point(p0.lo), point(p0.hi))
    ):
        return False
    if a0.lo < bound or top.lo < bound:
        return False
    if aa is not None:
        c0 = aa[2]
        if c0.lo < ch.hi and (a0 * (O - c0 * ch - _sin(c0) * sh)).hi > available.lo:
            return False
    data = _outer(r, r, top)
    end = None if data is None else _outer_angle(r, b, data, h)
    if end is not None:
        c0 = end[2]
        if c0.lo < ch.hi and (top * (c0 * ch + _sin(c0) * sh)).lo < bound:
            return False
    return True


def _quartic(intercept: I) -> None:
    turn = Q(27, 100)
    for left, right, crossed in ((Z, turn, False), (turn, TWO * turn, True)):
        for t in _slices(left, right):
            squares = (t - turn).sq() + turn.sq() if crossed else t.sq()
            y = TWO * intercept - Q(19, 50) * t - Q(6, 5) * squares
            z = y.sq() + Q(9, 10) * (HALF + t).sq()
            _need(y.lo >= 0 and z.lo > O.hi, "quartic projection comparison failed")


def main() -> None:
    """Replay the signed cut; reject if any closed box remains undecided."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    _global()
    intercept = Q(441, 1000)
    _quartic(intercept)
    _loose_countermodel()
    if args.mutate:
        _negative_control(intercept)
    stack = [(I(R1.lo, R2.hi), I(0, S), DEPTH)]
    weights = (400, 3, 20)
    count = 0
    while stack:
        box = stack.pop()
        count += 1
        if count > LIMIT:
            msg = f"budget exhausted at {tuple((p.lo / S, p.hi / S) for p in box)}"
            raise ValueError(msg)
        if _discard(box, intercept):
            continue
        i = max(range(len(box)), key=lambda j: weights[j] * (box[j].hi - box[j].lo))
        lo, hi = box[i].lo, box[i].hi
        mid = (lo + hi) // 2
        if mid in (lo, hi) or hi - lo < S // (1 << 21):
            msg = f"undecided box {tuple((p.lo / S, p.hi / S) for p in box)}"
            raise ValueError(msg)
        stack.extend(
            (
                (*box[:i], I(mid, hi), *box[i + 1 :]),
                (*box[:i], I(lo, mid), *box[i + 1 :]),
            ),
        )
    stdout.write(f"Coupled signed cut (+1/2° slack): {count} closed boxes\n")


def _loose_countermodel() -> None:
    # Old relaxation: use R in the loss but L in the inner W-length and cap.
    r, a, b, h = R1, Q(39, 100), Q(13, 40), Q(89, 1000)
    s, c = a.sq() + b.sq(), (r - L.sq()).sqrt()
    p = (O - r - s) / (TWO * r.sqrt() * a)
    pin = (O - TWO * r) / (TWO * r.sqrt() * c)
    q = (T2 - s - r - TWO * h * b * r.sqrt()) / (TWO * a * c)
    cg = Z - ((O - (O / (TWO * r) - O)) * HALF).sqrt()
    coe = q * _sin(pin) - pin * _sin(q)
    cos2p = O - TWO * p.sq()
    _need(_loss(r, O).lo > h.hi and s.hi < r.lo, "coupled scalar data")
    _need((coe * _sin(p) - p * _sin(coe)).hi < cg.lo, "loose individual bound")
    _need(cos2p.hi < cg.lo, "negative deficit feasible in the loose bound")
    long = HALF * h - SQRT3HALF * _sin(h)
    cap = (O - TWO * s + TWO * b.sq() * long) / (TWO * a.sq())
    _need((cos2p * cg + TWO * p * _sin(p) * _sin(cg)).hi < cap.lo, "loose cross bound")


def _negative_control(intercept: I) -> None:
    cell = (R1, O, L)
    _need(_discard(cell, intercept), "baseline control was not covered")
    _need(_discard(cell, Q(9, 20)), "control rejects raised projection intercept")


if __name__ == "__main__":
    main()
