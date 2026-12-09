"""Exact five-cap obstruction for every regular 38/38/24 triple-face assignment."""

from sys import argv, stdout

from check_triple import C_DEN, C_NUM, Ray, dot

N = 7
OUTSIDERS = N - 2
MAX_OTHER_LOW = OUTSIDERS - 2

# q_i, q_j; coordinates for outsiders whose low label is i, j, or itself.
CASES: tuple[tuple[int, int, Ray, Ray, Ray], ...] = (
    (5, 5, (), (), (-2,) * 5),
    (88, 88, (4,), (), (-45,) * 4),
    (81, 81, (-3,) * 2, (), (-52,) * 3),
    (81, 81, (-3,), (-3,), (-52,) * 3),
    (666, 814, (-114,) * 3, (), (-569,) * 2),
    (12654, 15466, (-2334,) * 2, (-1298,), (-11077,) * 2),
)


def slack(q: Ray, r: Ray) -> int:
    """Return signed-square slack, rejecting the wrong sign first."""
    qr = dot(q, r)
    if qr <= 0:
        msg = "wrong probe orientation"
        raise ValueError(msg)
    return (C_DEN * qr) ** 2 - C_NUM**2 * dot(q, q) * dot(r, r)


def replay(*, negate: bool) -> None:
    """Verify every possible low-label count after the pair pigeonhole."""
    required = {
        (i, j)
        for i in range(MAX_OTHER_LOW + 1)
        for j in range(i + 1)
        if i + j <= MAX_OTHER_LOW
    }
    counts = {(len(li), len(lj)) for _, _, li, lj, _ in CASES}
    if counts != required:
        msg = "missing count case"
        raise ValueError(msg)
    for a, b, li, lj, h in CASES:
        q: Ray = (a, b, *li, *lj, *h)
        if negate:
            q = tuple(-x for x in q)
        lows = (0,) * len(li) + (1,) * len(lj) + tuple(range(2 + len(li) + len(lj), N))
        if len(q) != N or sum(q) != 0 or len(lows) != OUTSIDERS:
            msg = "bad probe shape"
            raise ValueError(msg)
        values = []
        for k, low in enumerate(lows, 2):
            r = tuple(
                68 if i == low else 166 if i in (0, 1, k) else -100 for i in range(N)
            )
            values.append(slack(q, r))
        if min(values) <= 0:
            msg = f"overlap failed at counts {(len(li), len(lj))}"
            raise ValueError(msg)
        stdout.write(f"VERIFIED counts {(len(li), len(lj))}, min slack {min(values)}\n")


if __name__ == "__main__":
    replay(negate=argv[1:] == ["--opposite-probe"])
