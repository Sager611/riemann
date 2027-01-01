"""Independent integer replay for fixed sampled phases and their neighbors."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path

S = 10**10
F = 10**18
DIR = Path(__file__).resolve().parent
P = tuple[int, ...]
I = tuple[int, int]
CYCLES = [p for k in range(2,6) for p in permutations(range(5),k) if p[0]==min(p)]

def require(ok: bool, label: str) -> None:
    if not ok:
        raise ArithmeticError(label)

def lower(x: Q) -> int:
    return x.numerator//x.denominator

def upper(x: Q) -> int:
    return -lower(-x)

def sqrt_floor(x: Q) -> int:
    return isqrt(lower(x))

def neg(a: I) -> I:
    return -a[1],-a[0]

def trig(n: int) -> list[tuple[I,I]]:
    zero,one,half = (0,0),(F,F),(F//2,F//2)
    if n==6:
        v = sqrt_floor(Q(3*F*F,4))
        s = (v,v+1)
        return [(one,zero),(half,s),(neg(half),s),(neg(one),zero),
                (neg(half),neg(s)),(half,neg(s))]
    require(n==5,"n")
    v = isqrt(5*F*F)
    c = (lower(Q(v-F,4)),upper(Q(v+1-F,4)))
    d = (lower(Q(v+F,4)),upper(Q(v+1+F,4)))
    s = (sqrt_floor(Q((10*F+2*v)*F,16)),
         sqrt_floor(Q((10*F+2*(v+1))*F,16))+1)
    t = (sqrt_floor(Q((10*F-2*(v+1))*F,16)),
         sqrt_floor(Q((10*F-2*v)*F,16))+1)
    return [(one,zero),(c,s),(neg(d),t),(neg(d),neg(t)),(c,neg(s))]

def metric(code: int, x: list[P]) -> tuple[int,Q,Q,int]:
    require(code in (322,333),"r")
    r = Q(1,3) if code==333 else Q(161,500)
    c = Q(-1,2) if code==333 else 1-Q(1,2)/r
    require(2*r*(1-c)<=1 and 4*r*(1-c*c)<=1,"triangle diameter")
    require(-1<c<0,"triangle around origin")
    u = sqrt_floor(r*S*S)
    v = sqrt_floor((1-c*c)*r*S*S)
    w = (lower(c*(u+1)),upper(c*u))
    zero = (0,0)
    ps = [((u,u+1),zero,zero,zero),(w,(v,v+1),zero,zero),(w,(-v-1,-v),zero,zero)]
    radius = max(sum(t*t for t in a) for a in x)
    contact = max(sum(max((l-t)**2,(h-t)**2) for (l,h),t in zip(p,a,strict=True))
                  for a in x for p in ps)
    def sq(a: P,b: P) -> int:
        return sum((p-q)**2 for p,q in zip(a,b,strict=True))
    far = max(sq(a,b) for a,b in combinations(x,2))
    minlen = min(sq(a,b) for a,b in zip(x[::2],x[1::2],strict=True))
    require(radius<=r*S*S,"ball")
    require(contact<=S*S,"contacts")
    require(far<=S*S,"global diameter")
    return minlen,r-Q(radius,S*S),1-Q(contact,S*S),S*S-far

def normals() -> list[P]:
    line = (DIR.parents[1]/"borsukarc4/family.tsv").read_text().splitlines()[0]
    v = [Q(t)*10**9 for t in line.split()]
    require(len(v)==20 and all(t.denominator==1 for t in v),"family")
    return [tuple(map(int,v[i:i+4])) for i in range(0,20,4)]

def scores(nrm: list[P], x: list[P], cs: I, sn: I) -> tuple[int,int]:
    lo,hi = [[0]*5 for _ in range(5)],[[0]*5 for _ in range(5)]
    for i,j in permutations(range(5),2):
        a,b,u,v = (p-q for p,q in zip(nrm[i],nrm[j],strict=True))
        bounds = []
        for X,Y,U,V in x[2*i:2*i+2]:
            A,B,C = (a*X+b*Y)*F,u*U+v*V,u*V-v*U
            l,h = sorted((B*cs[0],B*cs[1]))
            L,H = sorted((C*sn[0],C*sn[1]))
            bounds.append((A+l+L,A+h+H))
        lo[i][j],hi[i][j] = min(t[0] for t in bounds),min(t[1] for t in bounds)
    def s(w: list[list[int]]) -> int:
        return min(sum(w[i][j] for i,j in zip(c,c[1:]+c[:1],strict=True)) for c in CYCLES)
    return s(lo),s(hi)

def main() -> None:
    nrm = normals()
    paths = sorted([*DIR.glob("best-*.tsv"),*DIR.glob("adj*-*.tsv")])
    require(bool(paths),"no witnesses")
    for path in paths:
        _,c,k = path.stem.split("-")
        code,n = int(c),int(k)
        x = [tuple(map(int,s.split())) for s in path.read_text().splitlines()]
        require(len(x)==10*n and all(len(p)==4 for p in x),"shape")
        d,r,g,f = metric(code,x)
        q = isqrt(d)
        tr = trig(n)
        nei = []
        for i in range(n):
            pts = x[10*i:10*i+10]
            l,h = scores(nrm,pts,*tr[i])
            require(l>=0,f"{code}/{n} phase {i}: scores")
            sig = ""
            for j in (-1,1):
                lo,hi = scores(nrm,pts,*tr[(i+j)%n])
                sig += "+" if lo>=0 else "-" if hi<0 else "?"
            nei.append(sig)
        print(f"{path.stem}: length >= {q//S}.{q%S:010d}; > .9999: "
              f"{d>(9999*S//10000)**2}; squared slacks R/C/D >= "
              f"{float(r):.9g}/{float(g):.9g}/{f/(S*S):.9g} (rounded for display); "
              f"adjacent {' '.join(nei)}")

if __name__ == "__main__":
    main()
