"""Exact dyadic cover for the shifted Q10 fan; see REVIEW_REQUEST.md."""

# ruff: noqa: INP001
from collections.abc import Callable
from sys import argv, stdout
from sys import exit as cli_exit

Interval = tuple[int, int]
PointBox = tuple[Interval, Interval, Interval]
PairBox = tuple[Interval, Interval, Interval, Interval, Interval, Interval]
Reject = Callable[[PointBox], bool]

S = 1 << 10
BOX_LIMIT = 500_000
ROOT_A: PointBox = ((0, S), (0, S // 2), (0, S // 2))
ROOT_B: PointBox = ((-3 * S // 4, S), (-S // 2, S // 2), (0, S // 2))
CENTRES = (
    (0, 0, S * S),
    (S, 0, 3 * S * S),
    *((-S // 2, j * S // 2, 3 * S * S) for j in (-1, 1)),
)
ROOT3_LOW = 1732
ROOT3_HIGH = 1733
ROOT3_DEN = 1000


def _minabs(a: Interval, c: int) -> int:
    return max(0, a[0] - c, c - a[1])


def _reject_geometry(box: PointBox) -> bool:
    s, h, k = box
    return any(
        _minabs(s, x) ** 2 + 3 * (_minabs(h, y) ** 2 + k[0] ** 2) > lim
        for x, y, lim in CENTRES
    )


def _a_test(bin_index: int, *, upper: bool) -> Reject:
    # v·c in [j/4,(j+1)/4]; 8*alpha=3(j+1)-4, 8*beta=4+j.
    num = 3 * (bin_index + 1) - 4 if upper else -(4 + bin_index)
    coef = num * (ROOT3_HIGH if num >= 0 else ROOT3_LOW)
    den = 8 * ROOT3_DEN

    def reject(box: PointBox) -> bool:
        s, h, k = box
        if s[1] < h[0]:
            return True
        hi = den * s[1] + max(coef * k[0], coef * k[1])
        return 5 * hi < 2 * den * S

    return reject


def _b_test(*, upper: bool, mutate: bool) -> Reject:
    num, den = (3, 4) if mutate else (2, 5)
    root_coeff = ROOT3_LOW if upper else -ROOT3_HIGH

    def reject(box: PointBox) -> bool:
        s, h, k = box
        # 2*lower(M) using the three W directions.
        m2 = max(2 * s[0], -s[1] + 3 * _minabs(h, 0))
        lo = ROOT3_DEN * m2 + 2 * min(root_coeff * k[0], root_coeff * k[1])
        return den * lo > 2 * ROOT3_DEN * num * S

    return reject


def _maxdiff(a: Interval, b: Interval) -> int:
    return max(abs(a[0] - b[1]), abs(a[1] - b[0]))


def _replace(box: PairBox, i: int, child: Interval) -> PairBox:
    s, h, k, t, j, m = [child if a == i else v for a, v in enumerate(box)]
    return s, h, k, t, j, m


def _cover(
    root: PointBox, left: Reject, right: Reject, *, top: bool
) -> tuple[int, int]:
    stack: list[PairBox] = [(*root, *root)]
    n = 0
    dmax = 0
    weights = (1, 2, 2, 1, 2, 2)
    while stack:
        box = stack.pop()
        n += 1
        if n > BOX_LIMIT:
            cli_exit("box budget")
        x, y = (box[0], box[1], box[2]), (box[3], box[4], box[5])
        ds = _maxdiff(x[0], y[0])
        dh = x[1][1] + y[1][1] if top else _maxdiff(x[1], y[1])
        dk = x[2][1] + y[2][1]
        d2 = ds * ds + 3 * (dh * dh + dk * dk)
        if d2 < 3 * S * S:
            dmax = max(dmax, d2)
            continue
        if left(x) or right(y) or _reject_geometry(x) or _reject_geometry(y):
            continue
        i = max(range(6), key=lambda j: (box[j][1] - box[j][0]) * weights[j])
        a, b = box[i]
        mid = (a + b) // 2
        if not a < mid < b:
            cli_exit(f"unresolved box: {box}")
        stack.extend(_replace(box, i, child) for child in ((a, mid), (mid, b)))
    return n, dmax


def _main() -> None:
    if argv[1:] not in ([], ["--mutate-b"]):
        cli_exit("unknown arguments")
    if not ROOT3_LOW**2 < 3 * ROOT3_DEN**2 < ROOT3_HIGH**2:
        cli_exit("invalid root bounds")
    mutate = bool(argv[1:])
    for j in range(4):
        n, bound = _cover(
            ROOT_A, _a_test(j, upper=True), _a_test(j, upper=False), top=True
        )
        stdout.write(f"A {j}/4..{j + 1}/4: {n} boxes; D² ≤ {bound}/{S * S}\n")
    n, bound = _cover(
        ROOT_B,
        _b_test(upper=True, mutate=mutate),
        _b_test(upper=False, mutate=mutate),
        top=False,
    )
    stdout.write(f"B poles: {n} boxes; D² ≤ {bound}/{S * S}\n")


if __name__ == "__main__":
    _main()
