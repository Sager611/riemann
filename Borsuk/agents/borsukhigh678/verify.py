"""Stand-alone check: boxes, exact matching and polytope vertices, no check.py imports."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, lcm

def require(test: bool) -> None:
    if not test:
        raise ValueError("not verified")


def envelope(n: int,g1: F,tolerance: F=F("1e-13")) -> tuple[int,int]:
    k=n+F(2,10**14)
    t=2-F(1,10**12)
    tau=t-8*tolerance-4*tolerance**2
    require(k*g1<1)
    # Retain exact squared angular ratio on the whole box. No rounding of roots.
    stack=[(F(1,n+1),g1,tau/2,F(2*n,n+1),0)]
    count,depth=0,0
    while stack:
        l,r,x,y,i=stack.pop()
        require(l<=r and x<=y<tau)
        c=max(F(j*(n-j))*r*r/((1-j*r)*(1-(n-j)*r)) for j in range(1,n))
        B=((1+r-x/2)/2)**2
        # If both tests fail, split. No point of D>=t is admissible in an accepted box.
        if (tau-y)**2>c*y*y or y+2*k*B-2*(1-k*r)*(x+l*(tau-y)**2/(4*c*B))<t:
            count+=1
            depth=max(i,depth)
            continue
        require(i<110 and count<300000)
        if 28*(r-l)>y-x:
            m=(l+r)/2
            stack.extend([(m,r,x,y,i+1),(l,m,x,y,i+1)])
        else:
            m=(x+y)/2
            stack.extend([(l,r,m,y,i+1),(l,r,x,m,i+1)])
    return count,depth


def xor(s: int) -> int:
    result=0
    for j in range(8):
        if (s>>j)&1:
            result^=j
    return result


def incidence() -> None:
    # Centre is bit 8; the other labels encode three-bit points directly.
    rows=[s for s in range(512) if s.bit_count()==5]
    ids=[1<<i for i in range(9)]
    active=[s for s in rows if s&256 and xor(s)!=0]
    bside=[s for s in rows if s<256]
    require(len(active)==len(bside)==56)
    adj={s:[t for t in bside if (s&t).bit_count()==1] for s in active}
    require(all(len(row)==4 for row in adj.values()))
    require(all(sum(t in row for row in adj.values())==4 for t in bside))
    matching: dict[int,int]={}
    def path(s: int,seen: set[int]) -> bool:
        for t in adj[s]:
            if t not in seen:
                seen.add(t)
                if t not in matching or path(matching[t],seen):
                    matching[t]=s
                    return True
        return False
    for s in active:
        require(path(s,set()))
    ratio=F(1000000192,1000000000)
    tab: dict[tuple[int,int],F]={}
    for s in sorted(rows,reverse=True):
        for i in ids:
            if not (s&i):
                continue
            t=(s^511)|i
            if i==256:
                val=(1+ratio)/2
            elif s<256:
                val=ratio/tab[t,i]
            elif s not in adj:
                val=(9-ratio)/8
            elif matching[t]==s:
                val=ratio*50/47
            else:
                val=F(979609067,10**9)
            tab[s,i]=val
    den=lcm(*(x.denominator for x in tab.values()))
    nums={key:int(v*den) for key,v in tab.items()}
    def cover(s: int) -> bool:
        v=[nums[s,i] for i in ids if s&i]
        return (sum(v)-3*den)**2+den**2<sum(x*x for x in v)
    def edge(s: int,i: int) -> bool:
        return nums[s,i]*nums[(s^511)|i,i]*ratio.denominator>=den**2*ratio.numerator
    require(len(nums)==630 and all(cover(s) for s in rows))
    for (s,i),v in nums.items():
        require(50*v>=47*den and 125*v<=133*den and edge(s,i))
        nums[s,i]=v-den//10**6
        require(not edge(s,i))
        nums[s,i]=v+den//10**6
        require(not cover(s))
        nums[s,i]=v
    print("126 rows; 315 edges; 1260 single-incidence mutations rejected")


Row=tuple[F,F,F,F]


def vertex(rs: tuple[Row,...]) -> tuple[F,F,F] | None:
    a=[list(r) for r in rs]
    for j in range(3):
        h=next((k for k in range(j,3) if a[k][j]),None)
        if h is None:
            return None
        a[h],a[j]=a[j],a[h]
        a[j]=[x/a[j][j] for x in a[j]]
        for k in range(3):
            if k!=j:
                a[k]=[x-a[k][j]*y for x,y in zip(a[k],a[j],strict=True)]
    return a[0][3],a[1][3],a[2][3]


def outsider() -> None:
    # Variables H', D=sum on S minus i, M'=largest. Linear relaxation with affine
    # distance test at the two endpoints of the patch tail. No bootstrap.
    z=F(1)+F("8.62e-8")*F("2.11")*F("2.4")/2
    require(F(".84")*F("1.24")>z and F(".84")*F(".6")>F("8.62e-8")*F("2.11")/2)
    constraints: list[Row]=[
        (F(-1),F(0),F(0),-F(15,4)),(F(1),F(0),F(0),F(27,5)),
        (F(0),F(-1),F(0),F(0)),(F(0),F(1),F(0),F(27,5)),
        (F(0),F(0),F(-1),F(0)),(F(0),F(0),F(1),F(27,5)),
        (F(1),F(-1),F(-5),F(0)),(F(-3),F(-4),F(0),F(-15)),
        (F(3),F(0),F(-5),F(10))]
    for e in (F(0),F(".2")):
        A=constraints+[(e,F(".74")-e,F(".94")-F("4.5")*e,z)]
        pts=[]
        for triple in combinations(A,3):
            v=vertex(triple)
            if v is None:
                continue
            h,d,m=v
            if all(a*h+b*d+c*m<=y for a,b,c,y in A):
                require(h<F("5.11") and d<F(".2") and h-d-4*m>F(".74"))
                pts.append(v)
        # In a bounded polyhedron no vertices means empty, also a certificate.
        require(len(pts)>=4 if e==0 else len(pts)==0)
    require(F("2.5")>F("1.9375")*F("1.25"))
    # Coverage increment at smallest possible sum of five patch coordinates.
    R=F(5)-F(7,15)
    require(R>F("4.5") and R-F("1.064")>3)
    require(F(".84")**2+F(".74")**2>F("1.000000192") and F(".74")>F("1.064")/2)
    require(F("4.4521")*F("8.62e-8")<2*F("1.92e-7"))
    print("mixed cases: both exact polytope vertex tests passed")


def maxima() -> None:
    # Independent interval enclosure via the lower product of the two maximum X's.
    # Variables theta, theta'; f(t)=(1+t^2)/(1+3t), bounded by box endpoints.
    delta=F("8.62e-8")
    top=F(8,3)-F(5,6)*(2-delta)
    # Use the exact fixed-sum residual.
    require(1<top<F("1.0000001"))
    p=top**2/4
    def loss(s: F,v: F) -> F:
        return 1+s*s-(3+3*s)*v-8*v*v-delta*(1+3*s+9*v)/2
    # For 0<=s<=.999999 use (1-s)(1+s+1.25s²+.5s³)>=1-s.
    require(delta*(1+3*top+9*p)/2<F("1e-6"))
    # On the remaining strip, either theta outside [.499,.501] costs >= .001998 in separation.
    require(loss(top,p)+F(".999999")**2-top*top>-F("4e-6"))
    require((3+3*F(".999999"))*F(".001998")**2/4>F("4e-6"))
    # Tighter value on the diagonal: polynomial factor upper <=4.
    require(1+top+F(5,4)*top**2+top**3/2<4)
    err=4*(top-1)+delta*(1+3*top+9*p)/2
    prod=err/(F(".499")*(1+3*F(".499")))**2
    require(prod<F("1e-6"))
    lo,hi=3+1/F(".501"),3+1/F(".499")
    m0=lo-6+10/hi
    m1=hi-6+10/lo+prod/m0
    dev=2*hi*prod/m0**2
    require(4*m1+dev<lo and 6*m0-dev>hi and m0-dev>F(".74") and dev<F(".2") and hi<F("5.11"))
    print("maximum/maximum: exact tight-product check passed")


def frame() -> None:
    d=F(427,10**10)
    r=F(4,9)-F(527,10**12)
    g=1-2*r
    require(9*g-1<d*(1-7*g) and r>F(7,16))
    lo,hi=(1-d)/9,1/(9-2*d)
    S=10**14
    root=F(isqrt((1-d)*S*S//1),S)
    ns=F(0)
    for x in (lo,hi):
        for y in (lo,hi):
            for t in (x,1+x):
                ns=max(ns,y*y+t*t-(y+t)**2/9)
    rem=1/(1+root)-F(1,2)
    require(ns<4*(F(".52")-rem)**2 and hi<2*lo)
    K=F(1000000021549,10**12)
    A,B,C=1-1/K,-2*d*F(".52"),F(10,9)*K-1-hi
    require(A>0 and B*B<4*A*C)
    require(K*K*F(19999999138,10**10)<2-F(1,10**12))
    print("polar dilation: vertex norms and discriminant passed")


if __name__=="__main__":
    for dim,end in ((6,F(422649730811,10**12)),(7,F(435110417734,10**12))):
        print(dim,"boxes/depth",envelope(dim,1-2*end))
        for g,eta in [(1-2*end+F(2,10**12),F(1,10**13)),(1-2*end,F(1,10**5))]:
            try:
                envelope(dim,g,eta)
            except ValueError:
                continue
            raise AssertionError("bad box accepted")
    incidence()
    outsider()
    maxima()
    frame()
