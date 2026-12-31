"""Audit all reduced rules using exact rational phase witnesses, no fitting library."""
from fractions import Fraction as Q
from pathlib import Path
from math import lcm,tan,isqrt
from collections import defaultdict
import gzip
import subprocess as sp
from core import cases,WORK
from verify import check_grid,S,require

def vector(g:int,f:int,param:list[str],t:Q,basis:list[list[Q]])->list[list[int]]:
    require(g in (0,1) and f in (-1,1),"symmetry")
    c=(1-t*t)/(1+t*t)
    s=2*t/(1+t*t)
    modes=list(map(Q,param[5:]))
    require(all(abs(a)<=Q(45,100) for a in modes),"domain")
    shift=list(map(Q,param[1:5]))+[Q(0)]
    norms=[sum(x*y for x,y in zip(col,[Q(1)]+modes)) for col in zip(*basis,strict=True)]
    normals=[]
    for i in range(5):
        a,b,u,v=norms[4*i:4*i+4]
        normals.append([a,b*(-1)**g,c*u-s*v,f*(s*u+c*v),shift[i]])
    d=lcm(*(x.denominator for normal in normals for x in normal))
    return [[int(d*x) for x in normal] for normal in normals]

def evaluate(name:str,pts:list[tuple[int,...]],k:int,w:list[list[int]])->int:
    labels=[]
    for i,p in enumerate(pts):
        x,y,u,v=p
        score=[a*x+b*y+c*u+d*v+e*S for a,b,c,d,e in w]
        b=max(range(5),key=score.__getitem__)
        for a in range(5):
            if a==b:continue
            noise=0 if i>=k else sum(abs(w[b][h]-w[a][h]) for h in range(4))
            require(score[b]-score[a]>noise,name+" ambiguous "+str(i))
        labels.append(str(b))
    lab=WORK/"reduced.col"
    lab.write_text("".join(labels)+"\n")
    ans=sp.check_output(["work/audit","work/reduced.grid",str(lab),str(k)],text=True)
    count,d,_,_=map(int,ans.split())
    require(count==16384 and d<=3*94850000**2,name+" oversize")
    return isqrt(d//3)+1

def main()->None:
    modes=[list(map(Q,l.split())) for l in Path("family.tsv").read_text().splitlines()]
    require(len(modes)==4 and all(len(m)==20 for m in modes),"basis")
    configs:dict[str,list[list[str]]]=defaultdict(list)
    for line in Path("reduced.tsv").read_text().splitlines():
        name,*values=line.split()
        configs[name].append(values)
    names=[f"{n}-{s}" for n in cases() for s in (191,747)]+Path("../borsukcomplete4/seeds.txt").read_text().splitlines()
    require(list(configs)==names,"sample list")
    sizes={"random":3,"star":46,"lens13":14,"lens19":20,"revolve":3,"nine":12,"balanced":5}
    for name in names:
        spec=name.split("-")[0]
        root=Path(".") if spec in cases() else Path("../borsukcomplete4")
        raw=gzip.decompress((root/"data"/(name+".gz")).read_bytes())
        pts=[tuple(map(int,row.split())) for row in raw.splitlines()]
        require(len(pts)==16384 and all(len(p)==4 for p in pts),"size")
        k=sizes[spec] if spec in sizes else check_grid(spec,pts)
        (WORK/"reduced.grid").write_bytes(raw)
        out=[]
        for d,(dim,g,f,_,*params) in enumerate(configs[name],5):
            require(d==int(dim)==len(params),"dimension")
            # Approximate tan only proposes a rational. No comparison depends on its accuracy.
            t=Q(round(10**12*tan(float(params[0])/2)),10**12)
            w=vector(int(g),int(f),params,t,modes)
            out.append(evaluate(name,pts,k,w))
        require(len(out)==4,"directions")
        print(name,*out,flush=True)

if __name__=="__main__":main()
