"""Port contacts from rational seeds, with optional anchor pins enclosed by intervals."""

from fractions import Fraction as Q

from chain_check import (
    BASE,
    DEN,
    GAP,
    Box,
    I,
    d2,
    dot,
    label,
    rational,
    reflect,
    require,
)

ROWS = (
    (9, 1, -1, -1, (299525470, 298725470, 298725470, -178893877, -165799256, 298725470, 298725470)),
    (9, 1, 0, -1, (299401278, 298601278, 298601278, -166725089, -134771873, 298601278, 298601278)),
    (9, 2, -1, -1, (-78973760, 454870714, 454070714, -78973760, -78973760, 203476807, 203476807)),
    (9, 2, 3, -1, (-40074091, 837174454, -98030550, -5523569, -5523569, 176025723, 176025693)),
    (9, 3, -1, -1, (-74219167, 324427233, 544908224, -74219167, -74219167, 213770606, 213770606)),
    (9, 3, 2, -1, (-77462343, -156377949, 495279074, -24420874, -24420838, 432432657, 432432616)),
    (9, 4, -1, -1, (-125725358, 296246826, 296246826, 297046826, -125725358, 190588772, 297046826)),
    (9, 5, -1, -1, (-125725356, 296246828, 296246828, -125725356, 297046828, 297046828, 190588755)),
    (9, 6, -1, -1, (-91624244, 399004854, 399004854, -91624244, -91624244, 399804854, 168682412)),
    (9, 7, -1, -1, (-91624244, 399004854, 399004854, -91624244, -91624244, 168682412, 399804854)),
    (13, 1, -1, 1, (237867103, 237067103, 237067103, 28069895, 28069895, 165501325, 165501325)),
    (13, 1, 0, 1, (203795100, 202995100, 138127169, 116883185, 116883184, 202995100, 202995100)),
    (13, 2, -1, 1, (-27224032, 393313679, 341009087, -27224032, -27224032, 187286681, 187286681)),
    (13, 2, 3, 1, (101804978, 781957712, -110403637, 62829314, 62829314, 78252311, 78252311)),
    (13, 3, -1, 1, (-26863103, 350577676, 351377676, -26863103, -26863103, 202748531, 202748531)),
    (13, 3, 2, 1, (-91132736, -122982894, 289153670, 219693865, 219693492, 288353670, 288353670)),
    (13, 4, -1, 1, (-50997210, 185903153, 185903153, 186703153, 171678654, 185903153, 185903153)),
    (13, 4, 5, 1, (-62172097, 259900029, 259900029, 260700029, -175955949, 259900029, 259900029)),
    (13, 5, -1, 1, (-50997210, 185903153, 185903153, 171678656, 186703153, 185903153, 185903153)),
    (13, 5, 4, 1, (-62172097, 259900029, 259900029, -175955949, 260700029, 259900029, 259900029)),
    (13, 6, -1, 1, (-25882428, 323775494, 323775494, -6917680, -6917680, 324575494, 93473735)),
    (13, 6, 7, 1, (-15399800, 397926475, 408473519, -15399800, -10394604, 409273519, -169626552)),
    (13, 7, -1, 1, (-25882428, 323775489, 323775489, -6917677, -6917677, 93473742, 324575489)),
    (13, 7, 6, 1, (-15399800, 397926475, 408473519, -10394604, -15399800, -169626552, 409273519)),
)


def nearest(p: Box) -> int:
    """The least maximal label, allowing exact rational ties."""
    if all(x.lo == x.hi for x in p[:8]):
        return max(BASE, key=lambda i: p[i].lo)
    return label(p)


def single(port: Box, mu: Box, branch: int) -> Box:
    """Choose the stated branch of the unit sphere above a rational projection."""
    flat = (*mu, port[8])
    return (*mu, port[8] + (I.p(1) - d2(flat, port)).sqrt() * I.p(branch))


def pinned(port: Box, anchor: Box, mu: Box, hue: int, lock: int) -> Box:
    """Bisect a strictly monotone anchor equation after subtracting sphere equations."""
    sign = I.p(1 if port[8].lo > 0 else -1)
    den = I.p(2) * port[8] * sign
    q = dot(port, port) - I.p(Q(1, 2))
    diff = [I.p((i == lock) - (i == hue)) for i in BASE]

    def point(t: I) -> Box:
        v = tuple(mu[i] + t * diff[i] for i in BASE)
        plan = sum((a * b for a, b in zip(v, port[:8], strict=True)), I.p(0))
        return (*v, (q + v[lock] - plan) * sign / den)

    lo, hi = -Q(1, 100000), Q(1, 100000)
    band = point(I(lo, hi))
    slope = (I.p(1) - port[lock] + port[hue]) * sign / den
    deriv = band[lock] - band[hue] - I.p(1) + I.p(2) * band[8] * slope
    require(deriv.hi < 0 and d2(anchor, point(I.p(lo))).lo > 1 > d2(anchor, point(I.p(hi))).hi, "pin bracket or sign")
    for _ in range(36):
        mid = (lo + hi) / 2
        r = d2(anchor, point(I.p(mid)))
        if r.lo > 1:
            lo = mid
        else:
            require(r.hi < 1, "undecided anchor root")
            hi = mid
    return point(I(lo, hi))


def additions(points: list[Box]) -> list[Box]:
    """Check every new-to-original pair and all pin/contact identities."""
    out: list[Box] = []
    for p, hue, pin, branch, seed in ROWS:
        mu = rational(tuple(Q(x, DEN) for x in (DEN - sum(seed), *seed)))
        y = pinned(points[p], points[pin], mu, hue, pin) if pin >= 0 else single(points[p], mu, branch)
        require(nearest(y) == hue, "wrong port blocker label")
        anchors = {p, pin} if pin >= 0 else {p}
        if p == 9 and hue in (4, 5):
            sister = 12 if hue == 4 else 11
            require(mu[hue] == mu[11 - hue], "not an exact diagonal tie")
            anchors.add(sister)
        for i, x in enumerate(points):
            r = d2(y, x)
            if i in anchors:
                require(r.lo <= 1 <= r.hi and r.hi - r.lo < Q(1, 10**12), "port or pin identity mismatch")
            else:
                require(r.hi < GAP, f"blocker added unintended contact at {p}, {hue}, {pin}, {i}")
        require(-Q(1, 2) < y[8].lo <= y[8].hi < Q(1, 2), "port height")
        out.extend((y, reflect(y)))
    return out
