"""Rational endpoint enclosures; Bernstein coefficients in two variables."""
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from math import comb, factorial, isqrt

ROWS=[
 (5,295044765950,34906585039886,1546,1891111587068,1794471558828),
 (6,287082854132,22439947525641,1410,1314011495422,1314011495422),
 (7,282120412599,5609986881410,1350,371949278973,367884872665),
 (8,278083074241,4986655005698,1270,334965577133,334965577133)]
EPS=Q(1,10**14)
SCALE=10**22

def need(ok: bool) -> None:
    if not ok:
        raise ArithmeticError("failed rational check")


def lo(v: Q) -> Q:
    need(v>=0)
    return Q(isqrt((SCALE*SCALE*v)//1),SCALE)


def hi(v: Q) -> Q:
    return lo(v)+Q(1,SCALE)


def atan(d: int,last: int) -> Q:
    return sum((Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(last+1)),Q(0))


def trig(x: Q,offset: int,last: int) -> Q:
    return sum(((-1)**i*x**(2*i+offset)/factorial(2*i+offset) for i in range(last+1)),Q(0))


@dataclass(frozen=True)
class Case:
    n: int
    r: Q
    h: Q
    b: Q
    z: Q
    zp: Q


def run(case: Case) -> Q:
    n=case.n
    N=n+1
    s=n//2
    t=n-s
    c2=Q(s*t,(s+1)*(t+1))
    w2=1-c2
    c=lo(c2)
    w=lo(w2)
    C=hi(c2)
    k=w/C
    M=(1-EPS)/(2*case.r)-1
    need(Q(".69")<M<c<=Q(".8") and M/C>Q(".982"))
    need(case.r*(1+Q(".98")**2+2*C*Q(".98"))<1-EPS)
    need(Q(2,1)/(1+Q(".98")+2*M)<Q(".6"))
    need(EPS/(2*case.r*Q(".98")**2)<2*EPS)
    L=N*comb(n,s)//(2 if s==t else 1)
    p=3 if n==5 else 4
    pi0=16*atan(5,15)-4*atan(239,4)
    pi1=16*atan(5,16)-4*atan(239,3)
    h,b=case.h,case.b
    need(0<2*h<b<pi0/2 and 5*b>2*pi1 and L*p*h<2*pi0)
    if n==5:
        need(L*(2*pi1-4*b)<2*pi0)
    P=M**2/(1-M**2)
    need(c2/Q(25)/(1+P)<Q(".102")**2)
    for i in range(1,n):
        j=n-i
        A=Q(i+1,i)
        W=max(Q(d*(N-d),N) for d in range(j+1))
        need(W/A<=c2/w2)
        if i not in (s,t):
            need(W/A<P)
        else:
            for d in range(j):
                for v in (Q(0),Q(".8")):
                    need((d+v*v-(d+v)**2/N)/A<P)
    # Distinct primary blocks have normalized indicator dot <=.8.
    for i in (s,t):
        for j in (s,t):
            for d in range(min(i,j)+1):
                if i==j==d:
                    continue
                need(N*d<=i*j or 25*(N*d-i*j)**2<=16*i*j*(N-i)*(N-j))
    need(2-2*M/C<Q(".19")**2)
    need(2-2*Q(".979")<Q(".21")**2)
    need(Q(".08")**2>2-2*lo(1-Q(".055")**2/M**2))
    need(Q(".48")**2<2-Q("1.6"))
    A0=M/C
    U=hi(1-M*M/c2)

    def column(j: int,Z: Q) -> list[tuple[Q,Q,Q,Q]]:
        kap=j*j-1
        need(kap*w2>=1 and 0<Z<Q(".02") and hi(Q(kap))*Z<Q(".055"))
        for z in (Z,Q(".102")):
            A=lo((M*M-kap*z*z)/c2)
            need(1-M*M/c2+(kap*w2-1)*z*z/c2-2*k*z*A<0)
        A1=lo((M*M-kap*Z*Z)/c2)
        need(A1>Q(".979"))
        # Degree-two Bernstein controls on [0,1/2], [1/2,1] for X and X².
        return [(A1+(A0-A1)*y,Z*(1-y),U*x,hi(Q(kap))*Z*(1-y))
                for x,y in [(Q(0),Q(0)),(Q(1,4),Q(0)),(Q(1,2),Q(1,4)),
                            (Q(3,4),Q(1,2)),(Q(1),Q(1))]]

    left=column(t,case.z)
    right=column(s,case.zp)
    best=Q(1)
    for angle in (h,b):
        sn=trig(angle,1,13)
        cs=trig(angle,0,13)
        K=c*cs+w*sn
        J=sn/C
        D=w*sn/C**2-trig(angle,0,14)/c
        need(sn>0 and cs>0 and K*min(left[0][0],right[0][0])>C and K>Q("1.2")*c2)
        for A,z,u,v in left:
            for B,d,a,e in right:
                best=min(best,K*A*B+J*(A*d+B*z)+D*z*d-u*e-v*a-M)
    need(best>2*EPS)
    return best


def main() -> None:
    for n,r,h,b,z,zp in ROWS:
        case=Case(n,Q(r,10**12),Q(h,10**15),Q(b,1000),Q(z,10**14),Q(zp,10**14))
        gap=run(case)
        print(n,"margin over M >",gap*10**15//1,"/ 10^15")
        for mutation in (replace(case,r=case.r+Q(1,10**12)),
                         replace(case,h=case.h+Q(1,10**15)),
                         replace(case,b=Q("1.25")),replace(case,z=case.z*Q(99,100))):
            try:
                run(mutation)
            except ArithmeticError:
                continue
            raise AssertionError("accepted mutation")
    print("16 mutations rejected")


if __name__=="__main__":
    main()
