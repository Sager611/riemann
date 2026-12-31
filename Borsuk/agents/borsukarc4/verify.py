"""Verify the frozen sample certificates. Rational enclosures; never trust generation trig."""
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from itertools import combinations
from math import factorial,isqrt
from pathlib import Path
import subprocess as sp
from core import cases,WORK
from check import metric,require,R

S=10**8
Point=tuple[int,...]
def atan(d:int,n:int)->Q:
    return sum((Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n)),Q(0))
PI=16*atan(5,20)-4*atan(239,6)
SQ=Q(isqrt(3*10**50),10**25)
@lru_cache(maxsize=None)
def trig(t:int)->tuple[Q,Q]:
    x=PI*Q((t+180)%360-180,180)
    cos=sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(18)),Q(0))
    sin=sum(((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(18)),Q(0))
    return cos,sin

def check_grid(name:str,site:list[Point])->int:
    specs=cases()[name]
    for i,(tag,angle) in enumerate(specs):
        p=R[tag]
        u,v=trig(angle)
        centre=(p.x-Q(p.y,2),p.y*SQ/2,p.r*u,p.r*v)
        require(all(abs(a-S*b/10000)<Q(9,10) for a,b in zip(site[i],centre,strict=True)),tag)
    return len(specs)

def cert(stem:str,idx:list[int],lo:int)->None:
    name=stem.split("-")[0]
    raw=gzip.decompress(Path("data",stem+".gz").read_bytes())
    pts=[tuple(map(int,row.split())) for row in raw.splitlines()]
    require(len(pts)==16384 and all(len(p)==4 for p in pts),stem)
    k=check_grid(name,pts)
    path=WORK/"verify.grid"
    path.write_bytes(raw)
    require(len(idx)==len(set(idx))==6 and min(idx)>=k and max(idx)<1536,stem)
    for i,j in combinations(idx,2):
        require(sum((x-y)**2 for x,y in zip(pts[i],pts[j],strict=True))>=3*lo*lo,"clique")
    result=[]
    for n in (1536,4096,8192,16384):
        lab=Path("data",f"{stem}-{n}.col")
        ans=sp.check_output(["work/audit",str(path),str(lab),str(k)],text=True)
        count,w,_,_=map(int,ans.split())
        require(count==n,stem)
        result.append(isqrt(w//3)+1)
    ans=sp.check_output(["work/replayfit",str(path),f"fits/{stem}.fit",str(k)],text=True)
    count,w=map(int,ans.split())
    print("sample",stem,k,lo,*result,count,isqrt(w//3)+1,flush=True)

if __name__=="__main__":
    metric()
    lines=Path("lower.tsv").read_text().splitlines()
    require([ln.split()[0] for ln in lines]==[f"{a}-{b}" for a in cases() for b in (191,747)],"sample list")
    for line in lines:
        stem,value,*ii=line.split()
        cert(stem,list(map(int,ii)),int(value))
