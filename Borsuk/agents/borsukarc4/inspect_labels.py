"""What the free search did to the exact breaking sites. No optimization."""
from pathlib import Path
from collections import Counter
import gzip
from math import atan2,pi
from core import cases
from check import R,require

def shape(name:str,seed:int)->None:
    stem=f"{name}-{seed}"
    colors=Path(f"data/{stem}-16384.col").read_text().strip()
    require(len(set(colors[:3]))==3,stem)
    sort=colors[:3]+"".join(sorted(set("01234")-set(colors[:3])))
    y="".join(str(sort.index(c)) for c in colors)
    specs=cases()[name]
    print(stem)
    points=[tuple(map(int,row.split())) for row in gzip.decompress(Path("data",stem+".gz").read_bytes()).splitlines()]
    owners:Counter[tuple[int,int]]=Counter()
    for i,((x,z,_,_),c) in enumerate(zip(points,y,strict=True)):
        k=R[specs[i][0]].k if i<len(specs) else (0 if x>=0 and 3*x*x>=z*z else (1 if z>=0 else 2))
        owners[k,int(c)]+=1
    print("full matrix",*[tuple(owners[i,j] for j in range(5)) for i in range(3)])
    for tag in R:
        if tag.startswith("P"):continue
        row=sorted((t,y[i]) for i,(r,t) in enumerate(specs) if r==tag)
        word="".join(c for _,c in row)
        cnt=tuple(word.count(str(j)) for j in range(5))
        print(tag,R[tag].k,cnt,word)
    for c in "34":
        angles=sorted(atan2(b,a)*180/pi for (_,_,a,b),c0 in zip(points,y,strict=True) if c0==c and a*a+b*b>0)
        gap=max(y-x for x,y in zip(angles,angles[1:]+[angles[0]+360],strict=True))
        print("span",c,round(360-gap,3))

for case in cases():
    for s in (191,747):shape(case,s)
