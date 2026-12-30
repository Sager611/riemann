"""Snap certificates plus rational core and subset checks. No optimisation required."""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
import subprocess as sp
from typing import TypeAlias

S=10**8
Point:TypeAlias=tuple[int,...]
Surd:TypeAlias=tuple[F,F]
V:TypeAlias=tuple[Surd,...]
D=Path("data")

def require(p:bool)->None:
    if not p:raise ArithmeticError("certificate failure")

def sign(a:F,b:F)->int:
    if a==0:return (b>0)-(b<0)
    if a<0:return -sign(-a,-b)
    return 1 if b>=0 or a*a>3*b*b else -1

def ds(x:V,y:V)->Surd:
    a=b=F(0)
    for (r,s),(t,u) in zip(x,y,strict=True):
        a+=(r-t)**2+3*(s-u)**2
        b+=2*(r-t)*(s-u)
    return a,b

def nofive(n:int,edges:list[tuple[int,int]])->bool:
    adj=[0]*n
    for i,j in edges:
        adj[i]|=1<<j
        adj[j]|=1<<i
    def visit(rem:int,colors:list[int])->bool:
        if rem==0:return False
        dom=6
        best=-1
        verts=rem
        idx=-1
        while verts:
            v=verts&-verts
            verts-=v
            i=v.bit_length()-1
            if (a:=sum(1 for c in colors if adj[i]&c))>5-dom or (a==5-dom and (adj[i]&rem).bit_count()>best):
                dom=5-a
                if dom==0:return True
                idx=i
                best=(adj[i]&rem).bit_count()
        bit=1<<idx
        for c,mask in enumerate(colors):
            if adj[idx]&mask:continue
            colors[c]|=bit
            if not visit(rem-bit,colors):return False
            colors[c]=mask
            if not mask:break
        return True
    return visit((1<<n)-1,[0]*5)

def star()->list[V]:
    j=json.loads(Path("../cex4/out/tstar_r333_cert.json").read_text())
    out:list[V]=[]
    for row in j["points"]:
        x,y,u,w=[(3*F(b),F(a)) for a,b in row]
        out.append((y,(-x[0],-x[1]),u,w))
    q=F(j["T2"])
    require(q*10**16>=90279296**2 and len(out)==46)
    edges=[]
    for i,k in combinations(range(len(out)),2):
        a,b=ds(out[i],out[k])
        if sign(a-3*q,b)>=0:edges.append((i,k))
    require(nofive(len(out),edges))
    return out

Z=(F(0),F(0))
P:list[V]=[((F(1),F(0)),Z,Z,Z),((F(-1,2),F(0)),(F(0),F(1,2)),Z,Z),
           ((F(-1,2),F(0)),(F(0),F(-1,2)),Z,Z)]
@dataclass(frozen=True)
class Box:
    lo:F
    hi:F

    def __add__(self,r:"Box")->"Box":
        return Box(self.lo+r.lo,self.hi+r.hi)
    def __neg__(self)->"Box":
        return Box(-self.hi,-self.lo)
    def __sub__(self,r:"Box")->"Box":
        return self+(-r)
    def __mul__(self,r:"Box")->"Box":
        corners=[x*y for x in (self.lo,self.hi) for y in (r.lo,r.hi)]
        return Box(min(corners),max(corners))
    def sqrt(self)->"Box":
        require(self.lo>=0)
        s=10**22
        return Box(F(isqrt(int(self.lo*s*s)),s),F(1+isqrt(int(self.hi*s*s)),s))

def box(a:int,d:int=1)->Box:
    return Box(F(a,d),F(a,d))

def seed(kind:str,xyz:list[Point],hard:list[V])->int:
    pts=P.copy()
    if kind=="star":pts=hard
    if kind=="nine":
        for z in P:
            for w in P:
                pts.append(tuple((-a/2,-b/2) for a,b in z[:2])+tuple((3*b/2,a/2) for a,b in w[:2]))
    if kind=="balanced":pts.extend([(Z,Z,(F(0),F(s,2)),Z) for s in (-1,1)][::-1])
    require(pts[:3]==P)
    for i,x in enumerate(pts):
        for (a,b),m in zip(x,xyz[i],strict=True):
            require(sign(S*a-m+1,S*b)>=0 and sign(S*a-m-1,S*b)<=0)
        for y in pts[:i]:
            a,b=ds(x,y)
            require(sign(a-3,b)<=0)
        a,b=ds(x,(Z,)*4)
        require(sign(a-1,b)<=0)
    if not kind.startswith("lens"):return len(pts)
    # Lens13/19: see PROOF.md for exact trig identities, compatibility and rounding.
    n=5 if kind=="lens13" else 8
    require(xyz[3]==((99900000 if n==5 else 99000000),0,0,0))
    a=box(3,4).sqrt()
    tiny=box(1,10**6)
    b=(a*tiny-tiny*tiny).sqrt()
    t=(box(3)*a*tiny).sqrt()
    one=box(1)
    h=box(5).sqrt()
    q=box(1,2).sqrt()
    zero=box(0)
    f=(h-one)*box(1,4)
    g=-(h+one)*box(1,4)
    l=(one-f*f).sqrt()
    m=(one-g*g).sqrt()
    dirs=[(one,zero),(f,l),(g,m),(g,-m),(f,-l)] if n==5 else [
        (one,zero),(q,q),(zero,one),(-q,q),(-one,zero),(-q,-q),(zero,-one),(q,-q)]
    for i,row in enumerate(xyz[4:4+2*n]):
        u,v=dirs[i%n]
        expected=(t-box(1,2),(a-tiny)*box(-1 if i<n else 1),b*u,b*v)
        require(all(y-1<=x.lo*S<=x.hi*S<=y+1 for x,y in zip(expected,row,strict=True)))
    return 4+2*n

def main()->None:
    hard=star()
    names=Path("seeds.txt").read_text().splitlines()
    lines=Path("lower.tsv").read_text().splitlines()
    require(len(names)==len(set(names))==30 and [ln.split()[0] for ln in lines]==names)
    for line in lines:
        name,ratio,*clique=line.split()
        points=gzip.decompress((D/(name+".gz")).read_bytes())
        xyz=[tuple(map(int,row.split())) for row in points.splitlines()]
        require(len(xyz)==16384 and all(len(row)==4 for row in xyz))
        k=seed(name.split("-")[0],xyz,hard)
        idx=list(map(int,clique))
        require(len(set(idx))==6 and min(idx)>=k and max(idx)<1536)
        for i,j in combinations(idx,2):
            require(sum((x-y)**2 for x,y in zip(xyz[i],xyz[j],strict=True))>=3*int(ratio)**2)
        path=Path("work/check.grid")
        path.write_bytes(points)
        upper=[]
        for n in (1536,4096,8192,16384):
            label=D/f"{name}-{n}.col"
            ans=sp.check_output(["work/audit",str(path),str(label),str(k)],text=True)
            count,w,_,_=map(int,ans.split())
            require(count==n and w<=3*S*S+20*S)
            upper.append(isqrt(w//3)+1)
        check=sp.check_output(["work/replayfit",str(path),f"fits/{name}.fit",str(k)],text=True)
        count,w=map(int,check.split())
        require(count<=53 and w<=3*93800000**2 and upper[-1]<92500000)
        print(name,ratio,*upper,count,isqrt(w//3)+1,flush=True)

if __name__=="__main__":main()
