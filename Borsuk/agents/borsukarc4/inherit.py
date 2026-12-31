"""Direct donor trial on the registered 38 samples; no further numerical fitting."""
from pathlib import Path
import numpy as np
from reduce import matrix
from align import planar,names
from affine import read,measure,A

def test(x:A,fields:list[str],cap:float)->float:
    g,f=int(fields[2]),int(fields[3])
    w,_,_=matrix(np.array(list(map(float,fields[5:]))))
    w[:,:2]=w[:,:2]@planar[g].T
    w[:,3]*=f
    labels=(x@w.T).argmax(axis=1)
    if measure(x[:512],labels[:512])[0]>=cap:return 2.
    for j in range(5):
        a=x[labels==j,:4]
        norm=(a*a).sum(axis=1)
        for k in range(0,len(a),96):
            d=norm[k:k+96,None]+norm-2*(a[k:k+96]@a.T)
            if d.max()>=3*cap**2:return 2.
    return measure(x,labels)[0]

rows=[line.split() for line in Path("work/reduced.tsv").read_text().splitlines()]
fits={(r[0],int(r[1])):r for r in rows}
for name in names:
    root=Path(".") if Path("data",name+".gz").exists() else Path("../borsukcomplete4")
    x,_=read(root,name)
    out:list[str]=[]
    for k in range(5,9):
        r=fits[name,k]
        if out and float(out[4])<float(r[4]):r=out+["0"]
        if float(r[4])>.94845:
            for src in sorted(names,key=lambda n:(n.split("-")[0]!=name.split("-")[0],float(fits[n,k][4]))):
                t=fits[src,k]
                q=test(x,t,min(.94845,float(r[4])))
                if q<.94845:
                    r=[name,str(k),t[2],t[3],str(q),*t[5:]]
                    break
        out=r.copy()
        out[1]=str(k)
        print(*out,flush=True)
