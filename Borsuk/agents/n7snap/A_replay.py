"""Independently replay A_tree.txt using exact rational interval arithmetic."""

from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from sys import argv


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, b: 'Interval') -> 'Interval':
        return Interval(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b: 'Interval') -> 'Interval':
        return Interval(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b: 'Interval') -> 'Interval':
        vals = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(vals), max(vals))

    def __truediv__(self, b: 'Interval') -> 'Interval':
        if b.lo <= 0:
            raise ValueError("nonpositive divisor")
        return self * Interval(1/b.hi, 1/b.lo)

    def __abs__(self) -> 'Interval':
        return Interval(max(self.lo, -self.hi, Q(0)), max(self.hi, -self.lo))

    def sq(self) -> 'Interval':
        a = abs(self)
        return Interval(a.lo**2, a.hi**2)

    def pos(self) -> 'Interval':
        return Interval(max(Q(0), self.lo), max(Q(0), self.hi))

    def sqrt(self) -> 'Interval':
        grid = 1 << 48
        if self.lo < 0:
            raise ValueError("negative radicand")
        f = isqrt(self.lo.numerator * grid**2 // self.lo.denominator)
        c = 1 + isqrt(self.hi.numerator * grid**2 // self.hi.denominator)
        return Interval(Q(f, grid), Q(c, grid))


def qi(n: int, d: int = 1) -> Interval:
    v = Q(n, d)
    return Interval(v, v)


ONE, HALF, QUARTER, LAM = qi(1), qi(1, 2), qi(1, 4), qi(23, 25)
Box = tuple[Interval, Interval, Interval]
GRID = 1 << 30
BASE: Box = (Interval(Q(317*GRID//1000, GRID), Q(3, 8)),
             Interval(Q(0), Q((GRID+2)//3, GRID)), Interval(Q(0), Q(1)))


def leaf(box: Box, op: str, vals: list[int]) -> bool:
    r, a, b = box
    f2 = ONE - a.sq()
    v = ONE - b.sq()
    sinv = ONE / r
    if op == 'F' and not vals:
        return (LAM*(ONE+a)).hi <= (f2.sqrt()+(ONE-LAM)*(sinv-f2).sqrt()).lo
    if op == 'D' and len(vals) == 3 and min(vals) >= 0:
        d, e, k = (qi(x, 100) for x in vals)
        total = d+e+k
        n = total-LAM.sq()
        if n.lo <= 0:
            return False
        kap = (d-LAM)*e/(total-LAM*d)
        cap = (f2.sqrt()-LAM).sq()-kap.sq()*v
        if cap.lo < 0:
            return False
        w = d*a-e*b
        res = (abs(LAM*w/total)-cap.sqrt()).pos()
        mixed = f2 + kap.sq()*v + (d-LAM).sq()*f2/n + (e+LAM*kap).sq()*v/n
        mixed = mixed + w.sq()/total + total*res.sq()/n
        return (d+e+r*(k-d-e+mixed)).hi <= 1
    if op != 'X' or len(vals) != 1:
        return False
    tag = vals[0]
    if tag == 1:
        return (r*f2).lo > Q(1, 3)
    if tag == 2:
        return min((b*(ONE-qi(2)*r)-qi(2)*r*a).hi,
                   (b*(ONE-qi(2)*a)-qi(3)*a.sq()).hi) < 0
    ell0 = sinv*HALF-ONE-a*b
    ell = ell0.pos()
    if tag == 3:
        return ell0.hi < 0 or (ell.sq()-v*(f2-sinv*QUARTER)).hi < 0
    p, q = b-a, (a+b)*a.sq()
    if tag == 4:
        return (p*f2*QUARTER-q).hi < 0
    kk = p*ell-qi(2)*a*v
    if tag == 5:
        return kk.hi < 0 or (kk*ell-q*v).hi < 0
    if tag == 6:
        f = f2.sqrt()
        hh = sinv*HALF/f-f
        if p.lo > 0:
            h0 = f*HALF+(f2*QUARTER-q/p).pos().sqrt()
            hh = Interval(min(hh.lo, h0.lo), min(hh.hi, h0.hi))
        return (kk.pos()*hh.sq()-q*ell).hi < 0
    return False


def cover(box: Box, stream: Iterator[str], count: Counter[str]) -> None:
    op, *args = next(stream).split()
    vals = list(map(int, args))
    count[op] += 1
    if op == 'S' and len(vals) == 1 and vals[0] in (0, 1, 2):
        j = vals[0]
        lo, hi = box[j].lo, box[j].hi
        mid = Q((lo+hi)*GRID//2, GRID)
        if not lo < mid < hi:
            raise ValueError('zero-width split')
        for cut in (Interval(lo, mid), Interval(mid, hi)):
            a, b, c = (cut if i == j else x for i, x in enumerate(box))
            cover((a, b, c), stream, count)
    elif not leaf(box, op, vals):
        raise ValueError(f'invalid leaf {op} {vals} at node {count.total()}')


def main() -> None:
    path = Path(argv[1]) if len(argv) == 2 else Path(__file__).with_name('A_tree.txt')
    with path.open(encoding='ascii') as f:
        if f.readline().rstrip('\n') != 'SNAP7-A-v1':
            raise ValueError('bad tree header')
        count: Counter[str] = Counter()
        cover(BASE, iter(f), count)
        if f.readline():
            raise ValueError('trailing data')
        print(f'VERIFIED SNAP+ exact rational replay: {dict(count)}')


if __name__ == '__main__':
    main()
