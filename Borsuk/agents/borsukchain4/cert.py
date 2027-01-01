"""Exact obstruction to testing only the six fixed starts."""
from pathlib import Path
from math import cos,sin,pi,isqrt
from fractions import Fraction as Q
import sys
from itertools import combinations
S=10**11
Site=tuple[int,int,int,int]
def require(test:bool,what:str)->None:
    if not test:raise ArithmeticError(what)
def sq(a:Site,b:Site)->int:
    return sum((x-y)**2 for x,y in zip(a,b,strict=True))
def wedge(x:Site,y:Site)->int:
    return x[2]*y[3]-x[3]*y[2]
def make()->None:
    with Path("six.tsv").open("w") as out:
        for j in (0,3):
            values=list(map(float,Path(f"work/six-{j}").read_text().split()))
            for i,(a,b,h,t) in enumerate(zip(values[::4],values[1::4],values[2::4],values[3::4],strict=True)):
                u=t+pi*(i//6)/3
                print(j,*(round(v*S*.999985) for v in (a,b,h*cos(u),h*sin(u))),file=out)
def qroot(r:Q)->int:
    return isqrt(S*S*r.numerator//r.denominator)
def check(j:int,sites:list[Site])->None:
    r=Q(322,1000) if j==0 else Q(1,3)
    c=1-Q(1,2)/r
    R=qroot(r)
    u=round(c*R)
    v=qroot(r*(1-c*c))
    p=[(R,0,0,0),(u,v,0,0),(u,-v,0,0)]
    require(len(sites)==36,"size")
    for x in sites:
        require(sq(x,(0,0,0,0))<=r*S*S,"ball")
        require(x[2]**2+x[3]**2>=(27*S//100)**2,"gate")
        require(all(sq(x,a)<=(S-4)**2 for a in p),"contact")
    require(max(sq(x,y) for x,y in combinations(sites,2))<=S*S,"diameter")
    low=min(sq(x,y) for x,y in zip(sites[::2],sites[1::2],strict=True))
    require(low>(9999*S//10000)**2,"long")
    def owner(x:Site)->int:
        scores=[a[0]*x[0]+a[1]*x[1] for a in p]
        k=scores.index(max(scores))
        require(all(scores[k]-scores[l]>8*S for l in range(3) if l!=k),"unique")
        return k
    for i,(a,b) in enumerate([(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]):
        row=sites[6*i:6*i+6]
        require(owner(row[4])==owner(row[5]),"owner")
        ray=(0,0,S*a,b*isqrt(3*S*S))
        # sort at the indicated ray using robust signs and exact cross products
        def half(x:Site)->int:
            w=wedge(ray,x)
            require(abs(w)>2*S,"uncertain seam")
            return int(w<0)
        for x,y in zip(row,row[1:]):
            require(half(x)<half(y) or (half(x)==half(y) and wedge(x,y)>0),"order")
    print(j,len(sites),isqrt(low),flush=True)
if __name__=="__main__":
    if "--make" in sys.argv:make()
    data={0:[],3:[]}
    for line in Path("six.tsv").read_text().splitlines():
        j,a,b,c,d=map(int,line.split())
        data[j].append((a,b,c,d))
    for j in (0,3):check(j,data[j])
