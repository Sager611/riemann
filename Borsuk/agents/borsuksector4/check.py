"""Exact rational slack checks for PROOF.md; no sampling or external packages."""
from fractions import Fraction as Q


def check(ok: bool, tag: str) -> None:
    if not ok:
        raise ArithmeticError(tag)
    print(tag, "ok")


def main() -> None:
    r = Q(".98")
    eps = 1 - r
    s, t = Q(".866"), Q(".867")
    check(r*r < Q(".966") and s*s < Q(".75") < t*t, "§3 roots")
    check(r/2 > 4*eps and Q("1.5")+t/2-4*r+(16+Q(1,16))*eps < 0, "§3 outer ball")
    check((t+eps/4)**2 + 1 < 3 and 4*s*(s-Q(".25")) > ((t-Q(".25"))**2+16)*eps,
          "§3 contact distances")
    check(Q(".75")+Q(".01")**2/4 < Q(".966") and
          1+Q(".75")+Q(".01")**2/4+Q(".02") < 3, "§5 inner fibres")
    p, q, d = Q(".731"), Q(".032"), Q(".03")
    limit = Q("2.9999")
    check(2+2*(1-p*p+q) < limit and (1+p)**2 < limit-d*d and
          3-limit+d*d < q*q, "§§6,8 exception thresholds")
    a, b = Q(".98"), Q(".63")
    cc = 3-(a+b)**2
    check(a*a < Q(".966") and cc+b*b < Q(".966") and
          0 < cc < Q(".64")**2 and 1+cc+b*b+Q(".64") < 3, "§7 arrays")
    lo, hi = Q("2.23606"), Q("2.23607")
    a0, a1 = Q(".9105"), Q(".9107")
    check(lo*lo < 5 < hi*hi and a0*a0*(5+hi) < 6 < a1*a1*(5+lo),
          "§9 pentagon")
    b0, b1 = Q(".714"), Q(".715")
    c0, c1 = Q(".67"), Q(".68")
    check((a1+b0)**2 < Q("2.64") < (a0+b1)**2 and
          (b1+c0)**2 < Q("1.92") < (b0+c1)**2, "§9 heights")
    check(a1*a1 < Q(".966") and Q(".36")+b1*b1 < Q(".966") and
          1+Q(".36")+b1*b1+Q(".6") < 3 and
          4*b1*b1*(5+hi)/8 < Q("1.37")**2 < Q("1.92"), "§9 distances")


if __name__ == "__main__":
    main()
