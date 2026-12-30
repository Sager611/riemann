"""Generate, validate and colour nested prefixes. Run build.sh first."""
import gzip
import json
from pathlib import Path
import subprocess as sp
import sys
import time
from math import sqrt
import numpy as np
from seeds import A, ROOT, M, Case, Q, audit, controls, core, far, finalists, grid, hard, helm

WORK=ROOT/'work'


def panel(n: int,trials: int) -> A:
    rng=np.random.default_rng(20261230+n)
    q,r=np.linalg.qr(rng.normal(size=(trials,n,n)))
    q*=np.sign(np.diagonal(r,axis1=1,axis2=2))[:,None,:]
    return np.concatenate((helm(n+1)[None,:,:],helm(n+1)@q))


def run(c: Case,size: int,frames: int,budget: int,dest: Path) -> None:
    start=time.monotonic()
    key=c.key
    out=dest/(key+'.gz')
    if out.exists():
        return
    p=core(c,size)
    assert p.shape[1]==c.n
    with (WORK/'input').open('wb') as f:
        p.tofile(f)
        panel(c.n,frames).tofile(f)
    cmd=[str(WORK/f'run{c.n}'),str(size),str(len(p)),str(c.mode),str(c.seed),
         str(int(c.r*M*M)),str(frames),str(budget),'512']
    lines=sp.check_output(cmd,cwd=WORK,text=True).splitlines()
    x=np.fromfile(WORK/'cloud',dtype=np.int32).reshape(size,c.n).astype(np.int64)
    audit(x,c)
    table=[]
    for line in lines:
        n,d,l,u,f,a,b,g,idx,col=line.split()
        ids=[int(t) for t in idx.rstrip(',').split(',')]
        assert len(set(ids))==c.n+2 and len(col)==int(n)
        assert min(int((z*z).sum()) for i in ids for j in ids if i<j for z in [x[i]-x[j]])==int(l)
        table.append([*map(int,(n,d,l,u,f,a,b,g)),ids,col])
    assert table[-1][0]==size
    tmp=out.with_suffix('.partial')
    with gzip.open(tmp,'wt',compresslevel=2) as fp:
        json.dump([[c.n,str(c.r),c.m,c.name,c.mode,c.seed,str(c.h)],len(p),frames,budget,table,x.tolist()],fp,separators=(',',':'))
    tmp.replace(out)
    print(key,round(time.monotonic()-start,2),*(f'{sqrt(int(line.split()[3]))/M:.5f}' for line in lines),
          'good',a,b,g,flush=True)


def pilot() -> list[Case]:
    return [Case(n,r,n+1,'regular',0,713+n) for n,r in [(5,Q('.4065')),(6,Q('.4278'))]]+[
        Case(n,Q(1,3),3,'regular',3,436+n) for n in (5,6)]


if __name__=='__main__':
    dest=WORK/sys.argv[1]
    dest.mkdir(exist_ok=True)
    arg=sys.argv[2]
    cases=list({'pilot':pilot,'hard':hard,'controls':controls,'grid':grid,'finalists':finalists,'far':far}[arg]())
    if len(sys.argv)>6:
        cases=[cases[int(i)] for i in sys.argv[6:]]
    for sample in cases:
        run(sample,int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),dest)
