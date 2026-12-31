"""Audit integer affine scores, including exact seed coordinates via grid-error intervals."""
from pathlib import Path
import gzip
import subprocess as sp
from math import isqrt
import sys
from core import cases
from verify import S,WORK,require,check_grid
from check import metric

def verify(stem:str,control:int=0)->None:
    root=Path("../borsukcomplete4" if control else ".")
    raw=gzip.decompress((root/"data"/(stem+".gz")).read_bytes())
    pts=[tuple(map(int,row.split())) for row in raw.splitlines()]
    k=control or check_grid(stem.split("-")[0],pts)
    w=[tuple(map(int,row.split())) for row in Path("scores",stem+".txt").read_text().splitlines()]
    require(len(w)==5 and all(len(row)==5 for row in w),"shape")
    labels=[]
    for i,x in enumerate(pts):
        scores=[sum(u*v for u,v in zip(row,(*x,S),strict=True)) for row in w]
        b=max(range(5),key=lambda j:scores[j])
        for a in range(5):
            if a==b:continue
            noise=0 if i>=k else sum(abs(w[b][h]-w[a][h]) for h in range(4))
            require(scores[b]-scores[a]>noise,stem+" ambiguous "+str(i))
        labels.append(str(b))
    src=WORK/"score.grid"
    src.write_bytes(raw)
    lab=WORK/"score.col"
    lab.write_text("".join(labels)+"\n")
    ans=sp.check_output(["work/audit",str(src),str(lab),str(k)],text=True)
    count,d,_,_=map(int,ans.split())
    require(count==16384 and (control>0 or d<=3*94850000**2),stem+" oversize")
    print(stem,isqrt(d//3)+1,flush=True)

if __name__=="__main__":
    metric()
    for name in cases():
        for seed in (191,747):verify(f"{name}-{seed}")
    if "--controls" in sys.argv:
        sizes={"random":3,"star":46,"lens13":14,"lens19":20,"revolve":3,"nine":12,"balanced":5}
        for ctrl in Path("../borsukcomplete4/seeds.txt").read_text().splitlines():
            verify(ctrl,sizes[ctrl.split("-")[0]])
