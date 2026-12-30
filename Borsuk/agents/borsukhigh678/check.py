"""Exact rational certificates for PROOF.md; no floating-point acceptance."""
from collections.abc import Callable
from fractions import Fraction as Q
from math import isqrt


def need(test: bool) -> None:
    if not test:
        raise ArithmeticError("certificate failed")


def reject(f: Callable[[], None]) -> None:
    try:
        f()
    except ArithmeticError:
        return
    raise AssertionError("mutation survived")


def convolution(*factors: list[Q]) -> list[Q]:
    out=[Q(1)]
    for p in factors:
        y=[Q(0)]*(len(p)+len(out)-1)
        for i,a in enumerate(out):
            for j,b in enumerate(p):
                y[i+j]+=a*b
        out=y
    return out


def cone2(n: int,g: Q) -> Q:
    b=n//2
    return g*g*b*(n-b)/((1-g*b)*(1-g*(n-b)))


def bound(n: int,g: Q,tau: Q=Q("1e-14"),eta: Q=Q("1e-13"),loss: Q=Q("1e-12")) -> None:
    """Quartic coefficients after q=(q0+q1 s)/(1+s)."""
    t=2-loss
    h=t-9*eta
    k=n+2*tau
    a=1-k*g
    need(Q(1,n+1)<=g<Q(1,n) and 0<=tau and a>0 and 0<eta<Q(1,4) and t<2)
    v=cone2(n,g)
    den=10**17
    c=Q(isqrt(v*den**2//1)+1,den)
    need(0<v<c*c<1)
    q=[h/(1+c),2-Q(2,n+1)]
    need(0<q[0]<q[1]<h)
    z=[(1+g-x/2)/2 for x in q]
    need(min(z)>0)
    one=[Q(1),Q(1)]
    first=convolution(z,z,[t-(2*k*g-1)*x for x in q],one)
    second=convolution(z,z,z,z)
    rem=[h-x for x in q]
    third=convolution(rem,rem,one,one)
    coef=[2*b-4*k*d+a*g*e/(c*c) for b,d,e in zip(first,second,third,strict=True)]
    need(len(coef)==5 and min(coef)>0)
    print(n,"quartic minima over rational coefficients >",min(coef)*10**15//1,"/ 10^15")


def limit(n: int,g: Q) -> None:
    """At t=2, eta=tau=0, q=2/(1+c); a failure already here cannot be tuned away."""
    v=cone2(n,g)
    s=10**20
    l=Q(isqrt(v*s*s//1),s)
    q0,q1=2/(1+l+Q(1,s)),2/(1+l)
    b=(1+g-q1/2)/2
    need(2*n*g>1 and 2*n*g<2 and b>0)
    need((2*n*g-1)*q0+2*n*b*b-(1-n*g)*g*(2-q0)**2/(2*v*b*b)>2)


def phi(t: list[Q]) -> Q:
    return (sum(t)-3)**2+1-sum((x*x for x in t),Q(0))


def thresholds(gain: Q=Q("1.92e-7"),v: Q=Q(".020390933")) -> None:
    h=1+gain/2
    s=Q(".94")
    low=1-gain/8
    u=1-v
    rows=[[h]+[low]*4,[h,(1+gain)/s]+[u]*3,[(1+gain)/low,s]+[(1+gain)/u]*3]
    for row in rows:
        need(min(row)>=s and max(row)<=Q("1.064") and phi(row)<-Q("1e-14"))
    need(h*h>=1+gain and low*rows[2][0]>=1+gain and rows[1][1]*s>=1+gain
         and u*rows[2][2]>=1+gain and gain>0)
    print("8: Phi",*(str(phi(row)) for row in rows))


def incidence_limit() -> None:
    g=Q("1.921e-7")
    u=Q(".979609066968")
    s=Q(".94")
    need(phi([1+g/2,(1+g)/s]+[u]*3)>0)
    need(phi([(1+g)/(1-g/8),s]+[(1+g)/u]*3)>0)


def patches(delta: Q=Q("8.62e-8"),cut: Q=Q(".74"),tail: Q=Q(".2")) -> None:
    s=Q(".94")
    pay=Q(1,2)
    h=Q("5.11")
    z=Q("1.000001")
    c=Q(7,3)
    p=s-pay*tail
    # Off-block mass, coverage, two patch cases and theta=0.
    need(Q(5,2)-Q(31,16)*Q(5,4)>0)
    need(tail<cut and 5-c*tail>Q(9,2) and 5-c*tail-Q("1.064")>3)
    need(p>0 and min(p/(h-3),Q(1,9))>delta/2)
    need(p*p+cut*cut>1+Q("1.92e-7") and cut>pay*Q("1.064"))
    need((h-3)**2*delta/2<Q("1.92e-7"))
    # Patch vs maximum. Exclude H' >= 5.4 first, then total dot <= z.
    L=Q("5.4")
    e=(h-3)*delta/2
    need(p*Q(3,5)>e and p*(1+Q(3,5)*(L-5))>1+e*(L-3))
    need(1+e*(L-3)<z)
    need(s-(4+pay)*tail>0 and 5*s/(4+pay)>z and cut>s*c/(4+pay))
    need(cut>s*c/5 and (z-s)/(cut-s*c/5)<tail)
    need(5+Q(5,3)*(z/s-1)<h and 5-4*z/s>cut and 4*cut/s>c)
    # Both maxima. s0=theta+theta' <= 1+delta; p0=theta theta'.
    w=1+delta
    need((1+3*w/2)**2/2<4 and (4+4*w+5*w*w+2*w**3)/4<4)
    need(32*delta/3<Q(".001")**2 and (1-4*delta-Q(".001"))/2>Q(".499"))
    need((1+delta+Q(".001"))/2<Q(".501"))
    need(3+1/Q(".501")>Q("4.995") and 3+1/Q(".499")<Q("5.005"))
    need(8*delta/(Q(".499")*(1+3*Q(".499")))**2<Q("1e-6"))
    need(Q(".99")<Q("4.995")-6+10/Q("4.995"))
    need(Q("5.005")-6+10/Q("5.005")+Q(".000002")<Q("1.01"))
    need(Q(".99")*Q(".000002")>Q("1e-6") and 2*Q("5.005")*Q(".000002")/Q(".99")<Q(".0001"))
    need(4*Q("1.01")+Q(".0001")<Q("4.995") and 6*Q(".99")-Q(".0001")>Q("5.005"))
    need(Q(".99")-Q(".0001")>cut and Q(".0001")<tail and Q("5.005")<h)


def scale(d: Q=Q("4.27e-8"),step: Q=Q("2.1549e-8"),gain: Q=Q("5.27e-10")) -> None:
    g=1/(9-2*d)
    need(0<gain<Q(1,144) and 81*gain/(1-63*gain)<=d)
    need(d<1 and g<Q(".111112") and (1-d)*Q(1,9)>Q(".111111"))
    # Polar remainder norm and projected edge estimates.
    need((1/Q(".500001")-1)**2<1-d)
    need(1-2*(1-d)/9+g<=1)
    need((1+g)**2+g*g-(1+2*Q(".111111"))**2/9<Q("1.03999")**2)
    need(2*g<Q("1.03999") and Q("1.03999")/2+Q(".000001")<Q(".52"))
    need((Q(10,9)*step-g+Q(1,9))*step/(1+step)>(Q(".52")*d)**2)
    need((1+step)**2*(2-Q("8.62e-8"))<2-Q("1e-12"))


def main() -> None:
    for n,r in [(6,Q(".422649730811")),(7,Q(".435110417734"))]:
        g=1-2*r
        bound(n,g)
        limit(n,g+Q("2e-12"))
        def bad_radius() -> None:
            bound(n,g+Q("2e-12"))
        def excess() -> None:
            bound(n,g,tau=Q(".00001"))
        reject(bad_radius)
        reject(excess)
    thresholds()
    incidence_limit()
    patches()
    scale()
    reject(lambda:thresholds(Q(0)))
    reject(lambda:thresholds(Q("1.93e-7")))
    reject(lambda:thresholds(v=Q(".020391")))
    reject(lambda:patches(delta=Q("8.63e-8")))
    reject(lambda:patches(cut=Q(".75")))
    reject(lambda:patches(tail=Q(".21")))
    reject(lambda:scale(gain=Q("5.28e-10")))
    reject(lambda:scale(step=Q("2.16e-8")))
    print("PASS: scalar bounds and 12 negative controls")


if __name__=="__main__":
    main()
