"""Find a small shared arc catalogue by greedy coverage of the profiled samples."""
from pathlib import Path
import numpy as np
from numpy.typing import NDArray

I=NDArray[np.int64]
gates=[204,190,168,160,164,172,176,180]
names=Path("seeds.txt").read_text().splitlines()
def rows(name:str)->I:
    return np.loadtxt(f"work/{name}.choices",dtype=np.int64,ndmin=2)

def scan(name:str)->I:
    out=np.full((len(gates),66,91),-1,dtype=np.int64)
    data=rows(name)
    for k,g in enumerate(gates):
        sub=data[data[:,0]==g]
        if not len(sub):continue
        for a in range(66):
            l=(95+a)*4
            x=1440-l-sub[:,3]
            y=sub[:,4+a]
            idx=np.flatnonzero(y>=x)
            for i in idx:
                low=max(0,(int(x[i])+3)//4-70)
                high=min(91,int(y[i])//4-69)
                if low<high:out[k,a,low:high]=sub[i,1]
    return out

m=np.stack([scan(n) for n in names])
ok=np.zeros(len(names),dtype=bool)
options:list[tuple[int,int,int]]=[]
while not ok.all():
    scores=(m[~ok]>=0).sum(axis=0)
    if scores.max()==0:raise ValueError([n for n,b in zip(names,ok,strict=True) if not b])
    best=np.argwhere(scores==scores.max())
    k,a,b=map(int,min(best,key=lambda r:abs(r[1]-5)+abs(r[2]-30)+abs(r[1]+25-r[2])))
    options.append((gates[k],95+a,70+b))
    ok|=m[:,k,a,b]>=0
    print(options[-1],ok.sum(),[n for n,covered in zip(names,ok,strict=True) if not covered])
with Path("catalogue.tsv").open("w") as out:
    for name in names:
        data=rows(name)
        for g,l,r in options:
            hit=data[(data[:,0]==g)&(data[:,2]>=4*l)&(data[:,3]>=1440-4*(l+r))&(data[:,4+l-95]>=4*r)]
            if not len(hit):continue
            starts=set(map(int,hit[:,1]))
            def run(j:int)->int:
                return next((d for d in range(1,721) if (j+d)%1440 not in starts or (j-d)%1440 not in starts),721)
            angle=max(sorted(starts),key=run)
            print(name,g,l,r,angle,run(angle),file=out)
            break
        else:raise ValueError(name)
