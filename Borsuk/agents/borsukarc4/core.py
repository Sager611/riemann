"""One corpus, shared by every classifier. Degrees are exact integers."""
from pathlib import Path
from math import sin,cos,radians,sqrt
import subprocess as sp
from check import R

WORK=Path("work")
Spec=tuple[str,int]
def cases()->dict[str,list[Spec]]:
    result:dict[str,list[Spec]]={}
    for line in Path("corpus.tsv").read_text().splitlines():
        name,n,step=line.split()
        out:list[Spec]=[("P0",0),("P1",0),("P2",0)]
        for i in ("0","1"):
            for t in range(0,360,360//int(n)):
                out.extend([("H"+i,t),("L"+i,(t+180)%360)])
        for j in range(18):
            out.extend([("L1" if j%2 else "A",20*j),("M" if j%2 else "H0",20*j)])
        if int(step):
            for row in R:
                if R[row].r:out.extend((row,t) for t in range(0,360,int(step)))
        result[name]=list(dict.fromkeys(out))
    return result

def core(name:str)->list[tuple[float,float,float,float]]:
    out=[]
    for row,t in cases()[name]:
        a=R[row]
        out.append(((a.x-a.y/2)/10000,a.y*sqrt(3)/20000,a.r*cos(radians(t))/10000,a.r*sin(radians(t))/10000))
    return out

def gen(name:str,seed:int,n:int)->Path:
    stem=WORK/f"{name}-{seed}"
    path=stem.with_suffix(".pts")
    src=stem.with_suffix(".core")
    src.write_text("".join(" ".join(map(str,row))+"\n" for row in core(name)))
    sp.run(["work/grow",str(src),str(path),str(n),str(seed),"0"],check=True)
    return path
