"""Exact second coverage check: sweep sigma, union closed delta intervals."""
from fractions import Fraction as Q
from pathlib import Path

type Box = tuple[Q, Q, Q, Q]


def boxes() -> list[Box]:
    lines = iter(Path("fans.txt").read_text(encoding="ascii").splitlines())
    result: list[Box] = []
    for _ in range(int(next(lines))):
        name, *header = next(lines).split()
        k = 2 if name in ("b033", "b035") else 1
        if list(map(Q, header[:5])) != [36*k, 42*k, 72, 2, 1]:
            raise ValueError(name)
        r, s, d, hr, hs, hd = map(Q, header[5:])
        if not (r-hr == Q(".96") and r+hr == Q(".966") and hs > 0 and hd > 0):
            raise ValueError(name)
        for _ in range(468*k):
            row = next(lines)
            if len(row) != 144 or min(row) < '"' or max(row) > '}':
                raise ValueError(name)
            for x, y in zip(row[::2], row[1::2], strict=True):
                if max(ord(x)-35, 0) + max(ord(y)-35, 0) > 90:
                    raise ValueError(name)
        result.append((s-hs, s+hs, d-hd, d+hd))
    if next(lines, None) is not None:
        raise ValueError("trailing data")
    return result


def main() -> None:
    # cos(55.77 degrees) >= Taylor_10(55.77 * (355/113) / 180) > 9/16.
    a = (Q("55.77") * Q(355, 113) / 180)**2
    if 1 - a/2 + a*a/24 - a**3/720 + a**4/40320 - a**5/3628800 <= Q(9, 16):
        raise ArithmeticError
    start, stop = Q("235.77"), Q(240)
    regions = boxes()
    cuts = sorted({start, stop} | {t for b in regions for t in b[:2] if start < t < stop})
    for left, right in zip(cuts, cuts[1:]):
        end = Q(0)
        for lo, hi in sorted((u,v) for x,y,u,v in regions if x <= left and right <= y):
            if lo <= end:
                end = max(end, hi)
        if end < 720 - 3*left:
            raise ValueError((left, right, end, 720 - 3*left))
    print(len(regions), "boxes cover all", len(cuts)-1, "closed slabs")


if __name__ == "__main__":
    main()
