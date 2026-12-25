"""cover_check.py: exact check that the closed contact boxes of fans.txt cover the contact region
    (K)  360 - thmax(rho) <= sigma <= 240,  0 <= delta <= 720 - 3 sigma   (degrees),  cos thmax(rho) = (2 rho - 3)/(2 rho)
for all rho in [3 r_lo, 3 r_hi]. Only rational arithmetic; cosines are enclosed by alternating Taylor sums.
usage: python cover_check.py fans.txt r_lo r_hi [drop_id]"""
import sys
from fractions import Fraction as Q

PI_LO, PI_HI = Q(314159265358979323846, 10**20), Q(314159265358979323847, 10**20)


def cos_lower(y):
    """Lower bound of cos y for a rational 0 <= y < 2: a partial Taylor sum ending with a negative term."""
    assert 0 <= y < 2
    s, t = Q(0), Q(1)
    for k in range(12):  # terms (-1)^k y^(2k)/(2k)!, last k = 11 is negative
        s += t if k % 2 == 0 else -t
        t = t * y * y / ((2 * k + 1) * (2 * k + 2))
    return s


def cos_sigma_upper(sigma):
    """Upper bound of cos(sigma degrees) for 180 <= sigma <= 270, from cos(sigma) = -cos(sigma - 180)."""
    assert 180 <= sigma <= 270
    return -cos_lower((sigma - 180) * PI_HI / 180)


def s_lower(rho):
    """Rational s with s <= 360 - thmax(rho), within 1e-12: cos thmax >= cos(360 - s) = cos s."""
    c, a, b = (2 * rho - 3) / (2 * rho), Q(220), Q(241)
    assert c >= cos_sigma_upper(a) and c < cos_sigma_upper(b)
    while b - a > Q(1, 10**12):
        m = Q(round((a + b) / 2 * 10**14), 10**14)
        a, b = (m, b) if c >= cos_sigma_upper(m) else (a, m)
    return a


def main():
    lines = open(sys.argv[1]).read().split("\n")
    r_lo, r_hi = 3 * Q(sys.argv[2]), 3 * Q(sys.argv[3])
    drop = sys.argv[4] if len(sys.argv) > 4 else None
    boxes, pos = [], 1
    for _ in range(int(lines[0])):
        h = lines[pos].split()
        n0, n1 = int(h[1]), int(h[2])
        pos += 1 + 6 * (n0 + n1)
        c, s = [Q(x) for x in h[6:9]], [Q(x) for x in h[9:12]]
        assert all(x > 0 for x in s)
        if h[0] != drop:
            boxes.append((h[0], [c[i] - s[i] for i in range(3)], [c[i] + s[i] for i in range(3)]))
    # grid of all box ends; the region lies in [r_lo, r_hi] x [s_min, 240] x [0, 720 - 3 s_min] with s_min below 360 - thmax(r_lo)
    s_min = Q(2315, 10)
    assert (2 * r_lo - 3) / (2 * r_lo) >= cos_sigma_upper(s_min), "s_min too large"
    ends = [(r_lo, r_hi), (s_min, Q(240)), (Q(0), 720 - 3 * s_min)]
    cuts = []
    for i, (a, b) in enumerate(ends):
        z = {a, b} | {x for _, lo, hi in boxes for x in (lo[i], hi[i]) if a < x < b}
        cuts.append(sorted(z))
    inside = outside = 0
    gaps = []
    for ra, rb in zip(cuts[0], cuts[0][1:]):
        layer = [b for b in boxes if b[1][0] <= ra and rb <= b[2][0]]
        s_ra = s_lower(ra)  # thmax decreases in rho, so sigma >= 360 - thmax(rho) >= s_ra in this layer
        for sa, sb in zip(cuts[1], cuts[1][1:]):
            column = [b for b in layer if b[1][1] <= sa and sb <= b[2][1]]
            below = sb <= s_ra
            delta_max = 720 - 3 * max(sa, s_ra)  # upper bound of delta on (K) in this column
            for da, db in zip(cuts[2], cuts[2][1:]):
                if below or da >= delta_max:  # the open cell does not meet (K)
                    outside += 1
                elif any(b[1][2] <= da and db <= b[2][2] for b in column):
                    inside += 1
                else:
                    gaps.append((ra, rb, sa, sb, da, db))
    print("boxes %d, grid cells: %d inside a box, %d outside (K), %d gaps" % (len(boxes), inside, outside, len(gaps)))
    for g in gaps[:3]:
        print("  gap: rho [%.8f, %.8f] sigma [%.8f, %.8f] delta [%.8f, %.8f]" % tuple(map(float, g)))
    print("COVERED for %s <= r <= %s" % (sys.argv[2], sys.argv[3]) if not gaps else "NOT COVERED")
    return 1 if gaps else 0


sys.exit(main())
