"""Generate radial completions in the sqrt(3) convention."""
from fractions import Fraction
from math import cos,sin,pi,sqrt,dist
from pathlib import Path
import json
import subprocess as sp
from typing import TypeAlias

V:TypeAlias=tuple[float,float,float,float]
A=sqrt(.75)
P:list[V]=[(1.,0.,0.,0.),(-.5,A,0.,0.),(-.5,-A,0.,0.)]
BODIES=["random","nine","lens13","lens19","balanced","revolve","star","mixed"]
WORK=Path("work")

def star()->list[V]:
    v:list[V]=[]
    for row in json.loads(Path("../cex4/out/tstar_r333_cert.json").read_text())["points"][3:]:
        x,y,u,w=[float(Fraction(a))*sqrt(3)+3*float(Fraction(b)) for a,b in row]
        v.append((y,-x,u,w))
    return v

def core(kind:str)->list[V]:
    x=P.copy()
    if kind=="nine":
        for p in P:
            for q in P:x.append((-.5*p[0],-.5*p[1],A*q[0],A*q[1]))
    elif kind.startswith("lens"):
        # e second, f first; shift f by -.5. The old apex lies on the p0 ray.
        n=5 if kind=="lens13" else 8
        u=1.e-6
        t=sqrt(3*A*u)
        b=sqrt(A*u-u*u)
        x.append((.999 if n==5 else .99,0.,0.,0.))
        for sign in (-1,1):
            for i in range(n):
                x.append((t-.5,sign*(A-u),b*cos(2*pi*i/n),b*sin(2*pi*i/n)))
    elif kind=="balanced":
        x.extend([(0.,0.,A,0.),(0.,0.,-A,0.)])
    elif kind in ("star","mixed"):
        x.extend(star())
        if kind=="mixed":
            for p in P:
                for q in P:
                    y=(-.5*p[0],-.5*p[1],A*q[0],A*q[1])
                    if all(dist(y,w)<=sqrt(3)+1e-14 for w in x):x.append(y)
    elif kind not in ("random","revolve"):
        raise ValueError(kind)
    if max(dist(p,q) for p in x for q in x)>sqrt(3)+1.e-13:raise ValueError("diameter")
    return x

def gen(kind:str,seed:int,n:int)->Path:
    stem=WORK/f"{kind}-{seed}"
    txt=stem.with_suffix(".core")
    txt.write_text("".join(" ".join(map(str,p))+"\n" for p in core(kind)))
    raw=stem.with_suffix(".pts")
    sp.run(["work/grow",str(txt),str(raw),str(n),str(seed),str(int(kind=="revolve"))],check=True)
    return raw
