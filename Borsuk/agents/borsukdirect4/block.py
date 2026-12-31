"""Optimise a compatible collection of 5 long pairs per angle, with free offsets."""
from math import cos,sin,pi
from pathlib import Path
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from corpus import triangle,RADII,A

I=NDArray[np.int64]
N=np.loadtxt("../borsukarc4/family.tsv")[0].reshape(5,4)
def rotate(t:float,g:int=1,f:int=1)->A:
    z=N.copy()
    z[:,1]*=g
    z[:,2:]=N[:,2:]@np.array([[cos(t),f*sin(t)],[-sin(t),f*cos(t)]])
    return z

class Model:
    def __init__(self,r:float,p:A,axes:list[A],slack:float=0.)->None:
        self.k=len(axes)
        self.n=n=10*self.k
        self.d=d=4*n+4*self.k+1
        self.r=r
        self.p=p
        left,right=np.triu_indices(n,1)
        keep=(left//2!=right//2)
        self.a,self.b=left[keep],right[keep]
        self.e=np.arange(n//2)*2
        h=np.zeros((4*n,d))
        for i in range(n):
            col=(i%10)//2
            start=4*n+4*(i//10)
            for s,j in enumerate(j for j in range(5) if j!=col):
                h[4*i+s,4*i:4*i+4]=axes[i//10][col]-axes[i//10][j]
                if col<4:h[4*i+s,start+col]=1
                if j<4:h[4*i+s,start+j]=-1
        self.h=h
        self.slack=slack
        self.u=np.repeat(np.eye(4)[None,:,:],n,axis=0)
        self.cache=np.empty(0)
        self.J=np.zeros((n*8+len(self.a)+n,d))
        self.w=np.arange(n)
        self.conn=np.arange(len(self.a))
        self.ne=np.arange(n//2)
    def eval(self,z:A)->tuple[A,A]:
        if np.array_equal(z,self.cache):return self.last,self.J
        self.cache=z.copy()
        n=self.n
        x=z[:4*n].reshape(-1,4)
        proj=x[:,None,:]-self.p
        c=x[self.a]-x[self.b]
        y=x[self.e]-x[self.e+1]
        sq=np.einsum("ij,ij->i",y,y)
        self.last=np.r_[self.r-(x*x).sum(axis=1),1-(proj*proj).sum(axis=2).ravel(),1-(c*c).sum(axis=1),1-sq,sq-z[-1],self.h@z-self.slack]
        J=self.J
        w=self.w
        J[w[:,None],4*w[:,None]+np.arange(4)]=-2*x
        J[n+(3*w[:,None]+np.arange(3))[:,:,None],4*w[:,None,None]+np.arange(4)]=-2*proj
        i=4*n
        J[i+self.conn[:,None],4*self.a[:,None]+np.arange(4)]=-2*c
        J[i+self.conn[:,None],4*self.b[:,None]+np.arange(4)]=2*c
        i+=len(self.a)
        for t in (0,1):
            J[i+self.ne[:,None],4*self.e[:,None]+np.arange(4)]=(-2+4*t)*y
            J[i+self.ne[:,None],4*(self.e[:,None]+1)+np.arange(4)]=(2-4*t)*y
            if t:J[i:i+n//2,-1]=-1
            i+=n//2
        J[i:]=self.h
        return self.last,J
    def run(self,seed:int,initial:A|None=None)->tuple[float,float,A]:
        rng=np.random.default_rng(seed)
        if initial is None:
            z=np.zeros(self.d)
            z[:4*self.n]=rng.normal(size=4*self.n)*.16
            z[-1]=.45
        else:z=initial
        grad=np.zeros(self.d);grad[-1]=-1
        ans=minimize(lambda v:-v[-1],z,jac=lambda v:grad,method="SLSQP",
                     constraints={"type":"ineq","fun":lambda v:self.eval(v)[0],"jac":lambda v:self.eval(v)[1]},
                     options={"ftol":1.e-10,"maxiter":200})
        return ans.x[-1],float(self.eval(ans.x)[0].min()),ans.x

def main()->None:
    for code,r in RADII.items():
        for ex in (0,1):
            model=Model(r,triangle(r,bool(ex)),[N])
            best=0.
            for j in range(3+(6 if code==333 else 0)):
                d,slack,z=model.run(134+j)
                print(code,ex,j,d,slack,flush=True)
                if d>best and slack>=-1.e-7:
                    best=d
                    np.savetxt(f"work/{code}-{ex}.pair",z,fmt="%.16g")
                if best>.99999999:break

if __name__=="__main__":main()
