"""Direct replay: centre coordinates checked by rational squaring; all pairs in batches."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import numpy as np
from cuts import S,cuts,sample

def require(test:bool)->None:
    if not test:raise ArithmeticError("failed inequality")

def constants()->None:
    lo,hi=Q(".866"),Q(".867")
    u=Q("0.000001")
    h=Q("1.499")
    defect=(h*h-Q(3,4))/2
    require(lo*lo<Q(3,4)<hi*hi)
    require(defect==Q(".7485005") and defect<h*Q(".4995"))
    require(3*lo*u>Q(".0016")**2 and 4*hi*u<Q(".0019")**2)
    require(hi*u+Q(".0019")/2<Q(".001")*(2*lo-u))
    require((defect-hi*Q(".001"))/h>Q(".498"))
    require(Q(".498")**2+Q(".05")**2>Q(".25"))
    require(Q(".498")*Q(".0016")-Q(".05")*Q(".0019")>hi*u)
    require(2*defect/h>Q(".998"))
    require(Q(".998")**2+Q(".064")**2>1)
    require(3*lo/(lo-u)<Q("1.74")**2)
    require(Q("1.74")*Q(".064")+Q(".002")<Q(".12"))
    require(Q(".15")-Q(".15")**3/6>Q(".12"))
    require((Q(".344")**2+Q(4,27))/2<Q(".14"))

def main()->None:
    constants()
    require(S==10**7)
    for c in cuts:
        for n in (1500,2400):
            stem=f"{c.name}-{n}-29"
            p=sample(c,n,29)
            require(bool((np.abs(p)<2*S).all()))
            # Every exact centre coordinate belongs to Q or Q*sqrt(3)/2.
            for j,(center,radius) in enumerate(c.balls()):
                unit=np.rint(S*np.array(center)).astype(np.int64)
                for i,(v,m) in enumerate(zip(center,unit,strict=True)):
                    coord=abs(int(m))
                    if j in (1,2) and i==0:
                        sq=Q(3,4)
                    elif c.name in ("contacts","large3") and j>=4 and i==2:
                        sq=Q(3,4)*(Q(".99999") if c.name=="contacts" else Q(".2"))**2
                    else:sq=Q(str(v))**2
                    require(max(0,coord-1)**2<=sq*S*S<=(coord+1)**2)
                # Only one coordinate per centre is irrational; the others
                # are exactly on-grid, so a one-unit allowance suffices.
                cap=9999900 if j==0 else isqrt(3*S*S)
                require(int(((p-unit)**2).sum(axis=1).max())<=(cap-2)**2)
            line=Path(f"labels/{stem}.col").read_text().strip()
            require(len(line)==n and set(line)<=set("01234"))
            labels=np.fromiter(map(int,line),dtype=np.int64)
            worst=0
            for label in set(labels):
                group=p[labels==label]
                for k in range(0,len(group),64):
                    diff=group[k:k+64,None,:]-group[None,:,:]
                    worst=max(worst,int((diff*diff).sum(axis=2).max()))
            require(worst<=3*(9998*S//10000)**2)
            print(stem,worst)

if __name__=="__main__":
    main()
