"""Independent exact replay: audit exported C++ values, not generator functions."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
Q, D, INF, N, H = 2**64, 10**9, 10**15, 512, 128
Pair = tuple[int, int]
Band = tuple[int, int, int]
Tile = tuple[list[Pair], list[Pair], list[Band]]
Iv = tuple[F, F]


def arc(n: int) -> Iv:
    z = sum((F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(56)), F(0))
    return z, z + F(1, 113*n**113)


# 2 atan(1/3) + atan(1/7) = pi/4 by the tangent addition formula.
PI = tuple(8*x + 4*y for x, y in zip(arc(3), arc(7)))


def taylor(x: F, power: int) -> Iv:
    assert 0 <= x <= F(3, 2)
    a = sum(((-1)**k * x**(2*k+power)/factorial(2*k+power)
             for k in range(20)), F(0))
    return a, a + x**(40+power)/factorial(40+power)


def angle(r2: F) -> Iv:
    lo, hi = F(0), F(3, 2)
    assert 4*r2*taylor(hi, 1)[0]**2 > 1 and hi < PI[0]/2
    for _ in range(77):
        m = (lo+hi)/2
        a, b = taylor(m, 1)
        if 4*r2*b*b < 1:
            lo = m
        elif a > 0 and 4*r2*a*a > 1:
            hi = m
        else:
            raise AssertionError("independent angle precision")
    return lo, hi


def r_bounds(r2: F) -> Iv:
    m = 2**96
    f = isqrt(int(r2*m*m))
    assert f*f <= r2*m*m < (f+1)**2
    return F(f,m), F(f+1,m)


def audit_rings(out: Path, count: int, data: list[tuple[int, list[Band]]]) -> None:
    cols = F("0.30"), F("0.307"), F("0.314")
    angles = list(map(angle, cols))
    assert F(6,5) > angles[0][1] and 0 < 3*angles[-1][0]-PI[1]
    tile_rows = [line.split() for line in (out/"parameters.tsv").read_text().splitlines()[1:]]
    n = 2 if count == 8 else 4
    cube = list(product(range(2), range(n), range(n)))
    assert len(tile_rows) == len(data) == count == len(cube)
    for tile, ((r, rings), row, (i,j,k)) in enumerate(zip(data, tile_rows, cube), 1):
        assert int(row[0]) == tile
        assert tuple(map(F, row[1:3])) == (cols[i], cols[i+1])
        a0, a1, l0, l1 = map(F, row[3:])
        assert (a0,a1,l0,l1) == tuple(F(x,n) for x in (j,j+1,k,k+1))
        rl, rh = r_bounds(cols[i])[0], r_bounds(cols[i+1])[1]
        assert F(r,Q)**2 >= cols[i+1]
        t0, t1 = angles[i+1][0], angles[i][1]
        p0, p1 = PI
        p = [a0*max(F(0),3*t0-p1), a1*max(F(0),3*t1-p0)]
        c0, c1 = 1-(1-a0)*(1-l0), 1-(1-a1)*(1-l1)
        b = [min((1-c0)*p0+(3*c0-2)*t for t in (t0,t1)),
             max((1-c1)*p1+(3*c1-2)*t for t in (t0,t1))]
        for (u,v,s), (al,ah), sign in zip(rings, (p,b), (1,-1)):
            assert 0 <= al <= ah < PI[0]/2
            if sign < 0:
                u,v = -v,-u
            assert F(u,Q) <= rl*taylor(ah,0)[0]
            assert F(v,Q) >= rh*taylor(al,0)[1]
            assert 0 <= F(s,Q) <= rl*taylor(al,1)[0]


def width(n: int) -> int:
    f = isqrt(n)
    w = f if f*f == n else f+1
    assert (w == 0 or (w-1)**2 < n) and n <= w*w
    return w


def intervals(r: int, rings: list[Band], n: int, sign: int) -> list[Pair]:
    step = Q//(2*n)
    out: list[Pair] = []
    for h in range(0,Q//2,step):
        v = [r*r-h*h] + [Q*Q-(h+s)**2 for _,_,s in rings]
        if min(v) < 0:
            out.append((1,0))
            continue
        w, x, y = map(width,v)
        z = [(a,b) if sign > 0 else (-b,-a) for a,b,_ in rings]
        out.append((max(-w,z[0][0]-x,z[1][0]-y), min(w,z[0][1]+x,z[1][1]+y)))
    return out


def bound(p: int, h: int, ax: int, other: int, dsq: int, add: bool) -> bool:
    if p == INF:
        return True
    # Compare axial cap to p/D times the adverse height, by squaring.
    z = p * (h + (Q//(2*N) if p < 0 else 0))
    x, y = ax*D, other*D

    def cap_le(k: int, strict: bool) -> bool:
        if x < k or (x == k and not strict):
            return True
        if add:
            d = k-y
            return d >= 0 and (dsq < d*d if strict else dsq <= d*d)
        d = y-k
        return d < 0 or (d == 0 and not strict) or (dsq > d*d if strict else dsq >= d*d)

    # At zero height a nonnegative axial point has no ratio constraint.
    return (h > 0 or cap_le(0,True)) and cap_le(z,False)


def audit_front(rows: list[Pair], slabs: list[Pair]) -> int:
    assert all(x>u and y<v for (x,y),(u,v) in zip(rows,rows[1:]))
    step = Q//(2*N)
    rad = [Q*Q-(k*step)**2 for k in range(2*N+1)]
    dsq = [x*D*D for x in rad]
    cells = 0
    for i, (a,b) in enumerate(slabs):
        if a>b:
            continue
        for j, (c,e) in enumerate(slabs):
            if c>e:
                continue
            x, y = a-e, b-c
            m = i+j
            if (x>0 and x*x>rad[m]) or y<0 or y*y<rad[m+2]:
                continue
            cells += 1
            lo, hi = -1, len(rows)
            while hi-lo>1:
                k = (lo+hi)//2
                if bound(rows[k][0],i*step,b,e,dsq[m],True):
                    lo = k
                else:
                    hi = k
            assert lo>=0 and bound(rows[lo][1],j*step,e,b,dsq[m+2],False), (i,j)
    return cells


def audit_support(boxes: list[Band], slabs: list[Pair]) -> int:
    count = 0
    for i,(a,b) in enumerate(slabs):
        if a>b:
            continue
        # A specific exported band may cover a slab, or a superset of it.
        assert any(lo*Q<=a*D and hi*Q>=b*D and s*2*H>=D*(i+1) for lo,hi,s in boxes), i
        count += 1
    return count


def load(out: Path, count: int) -> tuple[list[tuple[int, list[Band]]], list[Tile]]:
    tsv = (out/"ring_boxes.tsv").read_text().splitlines()
    assert tsv[0].startswith(f"# scale {Q};")
    data: dict[int, tuple[int, list[Band]]] = {}
    for line in tsv[1:]:
        i,r,a,b,h = map(int,line.split())
        data.setdefault(i,(r,[]))[1].append((a,b,h))
        assert data[i][0] == r
    assert list(data) == list(range(1,count+1)) and all(len(rs)==2 for _,rs in data.values())
    raw = (out/"tiles.hpp").read_text()
    assert f"constexpr int count={count};" in raw
    hdr = raw.split("return {",1)[1]
    chunks = re.findall(r"^  \{ \{\n(.*?)^    \} \},$",hdr,re.M|re.S)
    assert len(chunks)==count
    tiles: list[Tile] = []
    for chunk in chunks:
        n,s,h = chunk.split("    }, {\n")
        pair = r"\{(-?\d+),(-?\d+)\}"
        band = r"\{(-?\d+),(-?\d+),(-?\d+)\}"
        tiles.append(([(int(a),int(b)) for a,b in re.findall(pair,n)],
                      [(int(a),int(b)) for a,b in re.findall(pair,s)],
                      [(int(a),int(b),int(c)) for a,b,c in re.findall(band,h)]))
    return list(data.values()), tiles


def must_reject(check: str, rows: list[Pair], boxes: list[Band],
                slabs: list[Pair], support_slabs: list[Pair]) -> None:
    try:
        if check == "floor":
            audit_front([(u if u==INF else u-1,v-1) for u,v in rows],slabs)
        elif check == "clip":
            audit_front([(min(u,1000*D),min(v,1000*D)) for u,v in rows],slabs)
        elif check == "support":
            audit_support([(a+1,b-1,s-1) for a,b,s in boxes],support_slabs)
    except AssertionError:
        print(f"mutation rejected: {check}")
        return
    raise AssertionError(f"mutation accepted: {check}")


def main() -> None:
    parser = ArgumentParser()
    parser.add_argument("count", type=int, choices=(8, 32))
    args = parser.parse_args()
    out = HERE/str(args.count)
    data, tiles = load(out, args.count)
    audit_rings(out, args.count, data)
    for i, ((r,rs),(n,s,h)) in enumerate(zip(data,tiles),1):
        an, ass, ah = intervals(r,rs,N,1), intervals(r,rs,N,-1), intervals(r,rs,H,1)
        nc,sc,hc = audit_front(n,an),audit_front(s,ass),audit_support(h,ah)
        print(f"tile {i}: checked feasible grid-cell coverage north={nc} south={sc} bands={hc}")
        if i==1:
            for mutation in ("floor","clip","support"):
                must_reject(mutation,n,h,an,ah)


if __name__ == "__main__":
    main()
