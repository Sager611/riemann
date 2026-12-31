"""Falsify the quadrature gap. Hinge loss is a search method only."""
import numpy as np
from scipy.optimize import minimize
from block import rotate,pi,Model,RADII,triangle,A,N

def run(model:Model,seed:int,steps:int=800,target:float=.99993,initial:A|None=None)->tuple[float,float,A]:
    rng=np.random.default_rng(seed)
    n=model.n
    x=rng.normal(size=(n//2,4))
    x*=.43/np.linalg.norm(x,axis=1)[:,None]
    y=np.column_stack((x,-x)).reshape(-1,4)
    if initial is not None:z=initial[:-1]
    w=model.h[:,:-1]
    z=np.r_[y.ravel(),np.zeros(4*model.k)]
    a,b=model.a,model.b
    def loss(z:A)->tuple[float,A]:
        y=z[:4*n].reshape(-1,4)
        scores=np.minimum(0.,w@z-1.e-5)
        v=y[:,None]-model.p
        gap=np.maximum(0.,np.einsum("ij,ij->i",y,y)-model.r)
        out=np.maximum(0.,np.einsum("ijk,ijk->ij",v,v)-1.)
        delta=y[a]-y[b]
        far=np.maximum(0.,np.einsum("ij,ij->i",delta,delta)-1.)
        t=y[::2]-y[1::2]
        short=np.einsum("ij,ij->i",t,t)-target
        energy=gap@gap+np.sum(out*out)+far@far+short@short+4*(scores@scores)
        grad=gap[:,None]*y+np.einsum("ij,ijk->ik",out,v)
        active=far>0
        values=delta[active]*far[active,None]
        np.add.at(grad,a[active],values)
        np.add.at(grad,b[active],-values)
        grad[::2]+=short[:,None]*t
        grad[1::2]-=short[:,None]*t
        jac=2*w.T@scores
        jac[:4*n]+=grad.ravel()
        return .25*float(energy),jac
    res=minimize(loss,z,method="L-BFGS-B",jac=True,options={"ftol":1.e-18,"gtol":1.e-9,"maxiter":steps,"maxcor":20})
    z=np.r_[res.x,.99985]
    return float(res.fun),float(model.eval(z)[0].min()),z

if __name__=="__main__":
    for code,ex in [(333,0),(322,1),(3277,0),(331,1),(322,0),(3277,1),(331,0)]:
        r=RADII[code]
        m=Model(r,triangle(r,bool(ex)),[rotate(j*pi/2) for j in range(4)],1.e-5)
        for j in range(12):
            d,h,z=run(m,200+j)
            print(code,ex,j,d,h,flush=True)
            if d<1.e-11:
                np.savetxt(f"work/{code}.quad",z)
                break
        if d<1.e-11:break
