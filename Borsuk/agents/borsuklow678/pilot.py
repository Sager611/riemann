"""Numerical forecasts only: two-phase endpoint limit and three-phase obstruction."""
from math import acos, cos, pi, sin, sqrt


def estimate(n: int,r: float) -> tuple[float,float,float]:
    l=n//2
    c=sqrt(l*(n-l)/((l+1)*(n-l+1)))
    a=acos(c)
    k=sin(a)/c
    M=.5/r-1
    L=[60,70,280,315][n-5]
    h=2*pi/L/(3 if n==5 else 4)
    def end(t: int,z: float) -> tuple[float,float,float,float]:
        v=sqrt(t*t-1)*z
        b=sqrt(M*M-v*v)/c
        u=1-b*b-(z/c)**2-2*k*b*z-v*v
        return b,z,u,v
    def ray(t: int,ratio: float) -> tuple[float,float,float,float]:
        s,q=0.,.07
        for _ in range(55):
            w=(s+q)/2
            if end(t,w)[2]>0:
                s=w
            else:
                q=w
        b,z,u,v=end(t,s*ratio)
        return b,z,sqrt(max(0.,u)),v
    def pair(i: float,j: float) -> float:
        b,z,u,v=ray(n-l,i)
        d,t,U,V=ray(l,j)
        return (cos(a-h)*b*d+sin(h)/c*(z*d+t*b)+(k*sin(h)-cos(h))/c*z*t
                -u*V-v*U-M)
    x,y=ray(n-l,.99),ray(l,.99)
    def curve(p: tuple[float,float,float,float],q: float,angle: float) -> float:
        b,z,_,v=p
        return q*(b*cos(a-angle)+z*sin(angle)/c)-v*sqrt(max(0.,1-q*q))-M
    def middle(beta: float,delta: float) -> float:
        lo,hi=M/c,1.
        for _ in range(40):
            A=(lo+hi)/2
            if curve(x,M/(A*c),beta)>curve(y,A,delta):
                lo=A
            else:
                hi=A
        return max(curve(x,M/(A*c),beta),curve(y,A,delta))
    return (min(pair(i,j) for i in (0.,1.) for j in (0.,1.)),
            max(pair(.99,.99),*(middle(h*i/60,h*(60-i)/60) for i in range(61))),
            max(pair(.99,.99),middle(h,h)))


if __name__=="__main__":
    for n,r0 in zip(range(5,9),(.293,.286,.2818,.2779),strict=True):
        row=[]
        for i in range(3):
            lower,upper=r0,r0+.004
            for _ in range(29):
                r=(lower+upper)/2
                if estimate(n,r)[i]>0:
                    lower=r
                else:
                    upper=r
            row.append(round(upper,10))
        print(n,*row)
