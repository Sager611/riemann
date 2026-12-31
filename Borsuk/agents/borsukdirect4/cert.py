"""Exact integer checks: sites, contacts, and every directed cycle and endpoint choice."""
from fractions import Fraction as Q
from itertools import permutations,product,combinations
from math import isqrt
from pathlib import Path
import sys

S=10**10
P=tuple[int,int,int,int]
def require(test:bool,label:str)->None:
    if not test:raise ArithmeticError(label)

def dist(a:P,b:P)->int:
    return sum((u-v)**2 for u,v in zip(a,b,strict=True))

def floorroot(x:Q)->int:
    return isqrt(x.numerator*S*S//x.denominator)

def metric(pts:list[P],r:Q,ex:bool)->None:
    c=1-Q(1,2)/r if ex else Q(-1,2)
    root=floorroot(r)
    u=round(c*root)
    v=floorroot((1-c*c)*r)
    contacts=[(root,0,0,0),(u,v,0,0),(u,-v,0,0)]
    for x in pts:
        require(dist(x,(0,0,0,0))<=S*S*r,"radius")
        for p in contacts:
            require(dist(x,p)<=(S-4)**2,"contact")
    require(max(dist(x,y) for x,y in combinations(pts,2))<=S*S,"diameter")
    require(min(dist(x,y) for x,y in zip(pts[::2],pts[1::2],strict=True))>9999**2*(S//10000)**2,"long")

def norms()->list[P]:
    line=Path("../borsukarc4/family.tsv").read_text().splitlines()[0]
    w=[Q(x)*10**9 for x in line.split()]
    require(len(w)==20 and all(z.denominator==1 for z in w),"normal")
    return [(int(a),int(b),int(c),int(d)) for a,b,c,d in zip(w[::4],w[1::4],w[2::4],w[3::4],strict=True)]

def inequality(x:list[P],n:list[P],t:int,g:int,f:int)->None:
    # Each cyclic sum is A+B cos θ+C sin θ. Use tan(θ/2)=q for intervals.
    count=0
    for k in range(2,6):
        for loop in permutations(range(5),k):
            if loop[0]!=min(loop):continue
            for flags in product((0,1),repeat=k):
                a=b=c=0
                for pos,i in enumerate(loop):
                    j=loop[(pos+1)%k]
                    p,q,u,v=(l-m for l,m in zip(n[i],n[j],strict=True))
                    X,Y,U,V=x[2*i+flags[pos]]
                    a+=p*X+q*g*Y
                    b+=u*U+v*f*V
                    c+=u*f*V-v*U
                count+=1
                if t==-1:
                    # Interval q in [-8749/100000,8749/100000].
                    m=8749;h=100000
                    require((a+b)*h*h+(a-b)*m*m>=2*abs(c)*m*h,"arc ends")
                    if a>b and abs(c)*h<(a-b)*m:require((a+b)*(a-b)>=c*c,"vertex")
                elif t in (0,90,180,270):
                    require(a+{0:b,90:c,180:-b,270:-c}[t]>=0,"quarter-turn")
                else:
                    require(t in (60,120,240),"angle")
                    if t==240:c=-c
                    d=2*a+(b if t==60 else -b)
                    require((d>=0 and (c>=0 or d*d>=3*c*c)) or (c>0 and 3*c*c>=d*d),"surd")
    require(count==1448,"cycles")

def make()->None:
    with Path("multi.tsv").open("w") as out:
        for code in (333,322):
            for m,name in [(3,"triple"),(4,"quad")]:
                path=Path(f"work/{code}.{name}")
                if not path.exists():continue
                v=list(map(Q,path.read_text().split()))
                print(code,m,*(round(z*99995*S/100000) for z in v[:40*m]),file=out)
    with Path("blocks.tsv").open("w") as out:
        for code in (333,322):
            for fn in [Path(f"work/{code}-20.span"),*sorted(Path("work").glob(f"{code}-*.two"))]:
                v=list(map(Q,fn.read_text().split()))
                if fn.suffix==".span":t,g,f=-1,1,1
                else:
                    import re
                    m=re.fullmatch(r"[0-9]+-([0-9]+)-(-?1)-(-?1)",fn.stem)
                    if m is None:raise ValueError(fn.name)
                    t,g,f=map(int,m.groups())
                print(code,t,g,f,*(round(z*99995*S/100000) for z in v[:40 if t==-1 else 80]),file=out)

def main()->None:
    axes=norms()
    multi=set()
    for line in Path("multi.tsv").read_text().splitlines():
        code,m,*v=map(int,line.split())
        pts=list(zip(v[::4],v[1::4],v[2::4],v[3::4],strict=True))
        multi.add((code,m))
        require(m in (3,4) and len(pts)==10*m,"shape")
        metric(pts,Q(1,3) if code==333 else Q(322,1000),code==322)
        for i in range(m):inequality(pts[10*i:10*i+10],axes,360*i//m,1,1)
        print(code,m,"lists OK")
    require(multi=={(322,3),(333,3),(333,4)},"multi coverage")
    seen=set()
    for line in Path("blocks.tsv").read_text().splitlines():
        code,t,g,f,*v=map(int,line.split())
        pts=list(zip(v[::4],v[1::4],v[2::4],v[3::4],strict=True))
        require(len(pts)==(10 if t==-1 else 20),"shape")
        seen.add((code,t,g,f))
        metric(pts,Q(1,3) if code==333 else Q(322,1000),code==322)
        if t!=-1:inequality(pts[:10],axes,0,1,1)
        inequality(pts[-10:],axes,t,g,f)
        print(code,t,g,f,"OK")
    require(seen=={(code,*s) for code in (333,322) for s in [(-1,1,1),(60,1,1),(120,1,1),(180,1,1),(0,-1,1),(0,1,-1),(90,-1,-1)]},"coverage")

if __name__=="__main__":
    if "--make" in sys.argv:make()
    main()
