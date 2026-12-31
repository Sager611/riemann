"""Numerical support-tilted frame weights, common may-be-bad threshold .9999."""
import gzip
import json
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'borsukrot4'))
from attack import A,SEED,panel
from grow import grow,seeds


def calc(key: str,x: A,g: A) -> None:
    u=[]
    v=[]
    for i in range(0,len(x),64):
        z=cdist(x[i:i+64],x,'sqeuclidean')
        assert z.max()<=1+1e-8
        a,b=np.where(z>=.9999**2)
        mask=i+a<b
        u.append(i+a[mask]);v.append(b[mask])
    a,b=np.concatenate(u),np.concatenate(v)
    cnt=[]
    score=[]
    for j in range(0,len(g),64):
        y=x@g[j:j+64]
        score.append(y.max(1).sum(1)/np.sqrt(.8))
        c=y.argmax(2).astype(np.int8)
        m=c[:,a]
        left,edge=np.nonzero(m==c[:,b])
        bad=np.zeros((len(y),5),dtype=bool)
        bad[left,m[left,edge]]=True
        cnt.append(bad.sum(1))
    w=np.concatenate(score)
    z=np.concatenate(cnt)
    print(key,len(x),len(a),*np.bincount(z,minlength=6),
          *(round(float(np.average(z,weights=np.exp(t*(w-w.mean())))),5) for t in (0,-20,20)),
          round(float(np.exp(20*w).sum()**2/np.exp(40*w).sum()),1),
          round(float(np.average(z,weights=np.clip(np.exp(20*(w-2.5)),.1,10))),5),flush=True)


if __name__=="__main__":
    g=panel(int(sys.argv[1]),seed=9051)
    if sys.argv[2]=='fixtures':
        sys.path.insert(0,str(ROOT.parent.parent))
        from Borsuk.agents.borsuklift4.exact import decode
        for key,row in json.loads((ROOT/'borsuklift4/tests.json').read_text()).items():
            case=decode(row)
            calc('lift:'+key,np.array(case.p+case.x,float),g)
        sys.path.insert(0,str(ROOT/'borsukcap4'))
        from rings import inputs
        for key,_,p in inputs():
            calc('cap:'+key,np.array(p,float),g)
        for f in sorted((ROOT/'borsukarc4/data').glob('*.gz')):
            calc('arc:'+f.stem,np.loadtxt(f)/(1e8*np.sqrt(3)),g)
        sys.exit(0)
    for r in (.32,1/3,.345,.363,.366):
        for i,(name,p) in enumerate(seeds(r)):
            if name in ('simplex4','short','opposite'):
                calc(f'{r:.6f}-{name}',grow(p,r,SEED+10*i),g)
    for file in sorted((ROOT/'borsukcomplete45/data').glob('*8192.gz'))[::int(sys.argv[2])]:
        calc(file.stem,np.array(json.loads(gzip.decompress(file.read_bytes()))[6],float)/10**7,g)
