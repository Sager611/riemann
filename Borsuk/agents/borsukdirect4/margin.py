"""Report achieved, not optimal, compatible eight-frame blocker length."""
from block import rotate,pi,Model,RADII,triangle,A
from penalty import run
import numpy as np

def correct(model:Model,z:A)->float:
    n=model.n
    q=z[:-1].copy()
    # Sequential metric projections onto violated score halfspaces
    for _ in range(160):
        delta=model.h[:,:-1]@q
        idx=np.flatnonzero(delta<.000001)
        if not len(idx):break
        for i in idx:
            normal=model.h[i,:-1]
            q+=max(0.,2.e-6-normal@q)/(normal@normal)*normal
    x=q[:4*n].reshape(-1,4)
    if np.min(model.h[:,:-1]@q)<0:return 0.
    norm=(x*x).sum(axis=1)
    diam=np.max(norm[:,None]+norm-2*(x@x.T))
    scale=min(1.,np.sqrt(model.r/norm.max()),1/np.sqrt(diam))
    for p in model.p:
        a=x@p
        scale=min(scale,float(np.min((a+np.sqrt(a*a+norm*(1-model.r)))/norm)))
    q*=scale*(1-1.e-10)
    d=np.min(((x[::2]-x[1::2])**2).sum(axis=1))
    v=model.eval(np.r_[q,d-1.e-10])[0]
    if v.min()<-1.e-8:raise ArithmeticError(v.min())
    return float(np.sqrt(d))

for code,r in RADII.items():
    for ex in (0,1):
        m=Model(r,triangle(r,bool(ex)),[rotate(j*pi/2,g) for g in (1,-1) for j in range(4)],0.)
        for seed in range(6):
            z=None
            out=[]
            for target in (.99993,.985,.965):
                d,h,z=run(m,200+seed,1500 if z is None else 600,target,z)
                out.append(correct(m,z))
            print(code,ex,seed,*out,flush=True)
