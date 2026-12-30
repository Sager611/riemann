"""Independent exact bisection. No check.py imports, trigonometric library or Bernstein coefficients."""
from fractions import Fraction as F
from itertools import product
from math import comb

DATA=[
 (5,".295044765950",".034906585039886","1.546",".01891111587068",".01794471558828"),
 (6,".287082854132",".022439947525641","1.41",".01314011495422",".01314011495422"),
 (7,".282120412599",".005609986881410","1.35",".00371949278973",".00367884872665"),
 (8,".278083074241",".004986655005698","1.27",".00334965577133",".00334965577133")]
err=F(1,10**14)
pad=F(1,10**21)


def demand(ok: bool) -> None:
    if not ok:
        raise ValueError("not enclosed")


def root(x: F) -> F:
    a,b=0,10**22
    demand(0<=x<100)
    while b-a>1:
        m=(a+b)//2
        if m*m*x.denominator<=10**42*x.numerator:
            a=m
        else:
            b=m
    return a*pad


def series(x: F) -> tuple[F,F]:
    # cos/sin via Taylor series doubled from half angle; both errors < pad.
    u=x/2
    sn=cs=F(0)
    term=F(1)
    for i in range(32):
        if i%2:
            sn+=term
            term=-term
        else:
            cs+=term
        term*=u/(i+1)
    demand(abs(term)*10<pad and 0<x<F("1.56"))
    return cs*cs-sn*sn,2*cs*sn


def angle() -> F:
    # pi=4(atan(1/2)+atan(1/3))
    return sum((F(4*(-1)**i,(2*i+1)*k**(2*i+1)) for i in range(42) for k in (2,3)),F(0))


def replay(n: int,r: F,h: F,b: F,Z: F,W: F) -> None:
    N=n+1
    s=n//2
    t=n-s
    L=N*comb(n,s)//(1+(s==t))
    p=4-(n==5)
    pi=angle()
    demand(8*(F(1,2)**85)/85<pad)
    critical=2*pi/(p*L)
    demand(0<h<critical and 2*h<b<pi/2 and 5*b>2*(pi+pad))
    if n==5:
        demand(b>(pi+pad)*(L-1)/(2*L))
    C=F(s*t,(1+s)*(1+t))
    c,w=root(C),root(1-C)
    m=(1-err)/(2*r)-1
    U=root(1-m*m/C)+pad
    demand(F(".69")<m<c and m/(c+pad)>F(".982") and C<=F(".64"))
    demand((2*m+F("1.98"))*3>10 and r*F(".98")**2>F(1,4))
    demand(F(".98")**2+1+F("1.96")*(c+pad)<(1-err)/r)
    demand(F(".04")*C*(1-m*m)<F(".102")**2)
    for a in range(1,n):
        for v in product((F(0),F(1)),repeat=n-a-1):
            for d in (F(0),F(".8"),F(1)):
                B=sum(z*z for z in v)+d*d-(sum(v)+d)**2/N
                ratio=B*a/(a+1)
                demand(ratio*(1-C)<=C)
                if a not in (s,t) or d!=1 or not all(v):
                    demand(ratio*(1-m*m)<m*m)
    demand(2*(1-m/(c+pad))<F(".19")**2 and 2*(1-F(".979"))<F(".21")**2)
    demand((1-F(".08")**2/2)**2<1-(F(".055")/m)**2)
    for i,j in product((s,t),repeat=2):
        k=min(i,j)-int(i==j)
        demand(2-2*(N*k-i*j)/root(F(i*j*(N-i)*(N-j))/10000)/100>F(".48")**2)

    def column(j: int,x: F) -> tuple[F,F,F]:
        v=j*j-1
        demand((1-C)*v>=1 and 0<x<F(".02"))
        A=root((m*m-v*x*x)/C)
        V=(root(F(v))+pad)*x
        demand(A>F(".979") and V<F(".055"))
        for z in (x,F(".102")):
            D=root((m*m-v*z*z)/C)
            demand(D*D+v*z*z+2*w*z*D/(c+pad)+z*z/C>1)
        return A,V,m/(c+pad)-A
    a,V,l=column(t,Z)
    d,Y,k=column(s,W)
    for phi in (h,b):
        co,si=series(phi)
        K=c*(co-pad)+w*(si-pad)
        J=(si-pad)/(c+pad)
        D=(w*(si-pad)-(c+pad)*(co+pad))/C
        demand(J>0 and co>pad and K*min(a,d)>c+pad and K>F("1.2")*C)
        todo=[(F(0),F(1),F(0),F(1),0)]
        count=depth=0
        while todo:
            x,y,z,q,level=todo.pop()
            demand(level<150 and count<20000)
            l1,r1=x*x,y*y
            l2,r2=z*z,q*q
            low=K*(a+l*l1)*(d+k*l2)+J*(Z*(1-r1)*(d+k*l2)+W*(1-r2)*(a+l*l1))
            low+=D*Z*W*((1-l1)*(1-l2) if D<0 else (1-r1)*(1-r2))
            low-=U*(y*Y*(1-l2)+q*V*(1-l1))
            if low>m+2*err:
                count+=1
                depth=max(depth,level)
                continue
            if r1-l1>r2-l2:
                mid=(x+y)/2
                todo.extend([(x,mid,z,q,level+1),(mid,y,z,q,level+1)])
            else:
                mid=(z+q)/2
                todo.extend([(x,y,z,mid,level+1),(x,y,mid,q,level+1)])
        print(n,"near" if phi==h else "far",count,depth)

    # Endpoint counterexample when r increases by one tabulated unit.
    m0=1/(2*(r+F(1,10**12)))-1
    kap=t*t-1
    u0=root(1-m0*m0/C)
    left,right=F(0),F(".02")
    for _ in range(59):
        z=(left+right)/2
        A=root((m0*m0-kap*z*z)/C)+pad
        if A*A+kap*z*z+2*(w+pad)*z*A/c+z*z/C<=1:
            left=z
        else:
            right=z
    z=left
    A=root((m0*m0-kap*z*z)/C)+pad
    co,si=series(critical)
    co+=2*pad
    si+=2*pad
    up=((c+pad)*co+(w+pad)*si)*A*m0/c+si*z*m0/C-root(F(kap))*z*u0
    demand(up<m0 and (c+pad)*co-w*(si-4*pad)<m0)
    demand(0<z<F(".02") and A-pad>F(".979") and m0/(c+pad)>F(".98"))
    demand(kap*z*z<F(".055")**2 and m0>F(".69") and u0+pad<F(".2"))
    demand(2*(1-root(1-kap*z*z/(m0*m0)))<F(".09")**2)
    demand(1-(A-pad)**2<F(".21")**2)
    B=c*(A-pad)/m0
    demand(c*B>m0 and B>F(".99"))
    demand((F(".21")*(s+1))**2<(s-1)*F(".979")**2)
    demand((F(".2")*(t+1))**2<(t-1)*F(".98")**2)
    demand((F(".08")*(t+1))**2*(t-1)<F(".99")**2 and F(".055")/m0<F(".08"))
    demand(critical+pad<F(".035"))
    print(n,"two actual phases at r + 1e-12 checked")


if __name__=="__main__":
    for dim,*row in DATA:
        vals=[F(z) for z in row]
        replay(dim,*vals)
