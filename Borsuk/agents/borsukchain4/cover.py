"""Adversarial full-circle coverage, variable interval widths."""
import numpy as np
from mesh import Mesh,R,minimize,A
def run(c:Mesh,z:A,t:float,steps:int)->tuple[float,A]:
    ans=minimize(c.loss,z,args=(t*t,),jac=True,method="L-BFGS-B",options={"maxiter":steps,"maxcor":20,"ftol":1.e-19,"gtol":1.e-10})
    return float(ans.fun),ans.x
if __name__=="__main__":
    for j,ex in [(0,1),(3,0)]:
        c=Mesh(R[j],ex,6,.270015)
        c.safe=1.e-5
        z=np.loadtxt(f"work/6-{j}.candidate")
        c.assign(z)
        val,z=run(c,z,.99994,1200)
        np.savetxt(f"work/six-{j}",z)
        print("six",j,val,*c.own,flush=True)
    for m in (6,8,10,12,16,24):
        for j,ex in [(0,1),(3,0)]:
            c=Mesh(R[j],ex,m)
            c.cover=True
            best=1.
            for k in range(8):
                seed=500+k
                z=c.init(seed)
                c.assign(z)
                val,z=run(c,z,.9999,500)
                if val<best:
                    best=val
                    np.savetxt(f"work/{m}-{j}.cover",z)
                print(m,j,k,val,*c.own,flush=True)
                if val<1.e-14:break
