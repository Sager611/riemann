"""Unit-diameter inputs: four squared radii, two triangle shapes, four saturation orders."""
from pathlib import Path
from math import sqrt,pi,cos,sin
import numpy as np
from numpy.typing import NDArray

A=NDArray[np.float64]
RADII={322:.322,3277:.3277,331:.331,333:1/3}

def triangle(r:float,ex:bool)->A:
    x=1-1/(2*r) if ex else -.5
    y=sqrt(max(0.,1-x*x))
    return sqrt(r)*np.array([[1.,0.,0.,0.],[x,y,0.,0.],[x,-y,0.,0.]])

def mesh(k:int)->A:
    a=np.arange(k)*2*pi/k
    return np.column_stack((np.cos(a),np.sin(a)))

def sample(code:int,ex:bool,kind:int,n:int=768)->A:
    r=RADII[code]
    rng=np.random.default_rng(116+kind)
    p=triangle(r,ex)
    pts=np.zeros((n,4))
    pts[:3]=p
    num=3
    if kind in (0,1):
        # Equivalent of adversarial C rows: parallel rings in a signed regular
        # triangle. Place their centres as far out as the active contacts allow.
        a=.49 if kind==0 else .44
        sign=-1. if kind==0 else 1.
        while True:
            h=sqrt(1-3*a*a)/2
            c=sign*a*mesh(3)
            if np.max(((c[:,None,:]-p[None,:,:2])**2).sum(axis=2)+h*h)<=1+1.e-14:break
            a-=.001
        for v in c:
            pts[num:num+48,:2]=v
            pts[num:num+48,2:]=h*mesh(48)
            num+=48
        if a*a+(.5+h)**2<=1+1.e-14:
            pts[num:num+48,2:]=.5*mesh(48)
            num+=48
    if kind==2:
        # Saturate contact-plane directions slightly displaced into a common
        # transverse direction; challenge the small-angle assumption.
        for theta in 2*pi*np.arange(36)/36:
            v=np.array([cos(theta),sin(theta),.01,.003])
            v/=np.linalg.norm(v)
            pts[num]=radial(pts[:num],v,r)
            num+=1
    while num<n:
        v=rng.normal(size=4)
        if num%7==0:v[2:]*=.002
        elif num%7==1:v[:2]*=.001
        elif num%7==2:
            v=p[int(rng.integers(3))].copy()
            v[2:]=rng.normal(size=2)*.07
        pts[num]=radial(pts[:num],v/np.linalg.norm(v),r)
        num+=1
    sq=(pts*pts).sum(axis=1)
    if sq.max()>r+1.e-10 or (sq[:,None]+sq-2*(pts@pts.T)).max()>1+1.e-10:raise ArithmeticError(code,ex,kind)
    return pts

def radial(x:A,v:A,r:float)->A:
    proj=x@v
    return min(sqrt(r),float((proj+np.sqrt(1-(x*x).sum(axis=1)+proj*proj)).min()))*v

if __name__=="__main__":
    for code in RADII:
        for ex in (0,1):
            for kind in range(4):
                x=sample(code,bool(ex),kind)
                np.savetxt(f"work/{code}-{ex}-{kind}.pts",x,fmt="%.17g")
    np.savetxt("work/normals",np.loadtxt("../borsukarc4/family.tsv")[0].reshape(5,4),fmt="%.9f")
