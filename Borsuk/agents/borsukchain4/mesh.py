"""Simultaneous compatible chains. Penalise unit-distance, gate and seam errors."""
from math import pi,acos
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from gates import R,contacts,A

class Mesh:
    def __init__(self,r:float,ex:int,m:int,gate:float=.27)->None:
        self.r=r;self.m=m;self.n=6*m;self.g=gate
        self.cover=False
        self.safe=0.
        a=acos(1-1/(2*r))
        b=2*pi-2*a
        self.p=contacts(r,*[(2*pi/3,2*pi/3),(a,a),(a,b)][ex])
        self.i,self.j=np.triu_indices(6*m,1)
        self.phases=np.repeat(np.arange(m)*2*pi/m,6)
        self.indices=np.arange(6*m)
        self.tag=np.arange(m)*6+4

    def init(self,seed:int)->A:
        rng=np.random.default_rng(seed)
        z=rng.uniform(-.3,.3,(self.n,4))
        z[:,2]=rng.uniform(.32,.54,self.n)
        z[:,3]=np.tile(np.deg2rad([4.,106.,111.,218.,224.,354.]),self.m)
        return z.ravel()

    def assign(self,z:A)->None:
        w=z.reshape(self.n,4)[:,:2]@self.p.T
        self.own=(w[self.tag]+w[self.tag+1]).argmax(axis=1)
        self.v=np.repeat(self.p[self.own],2,axis=0)
        self.t=np.column_stack((self.tag,self.tag+1)).ravel()

    def loss(self,z:A,target:float)->tuple[float,A]:
        a=z.reshape(self.n,4)
        angles=a[:,3]+self.phases
        dirs=np.column_stack((np.cos(angles),np.sin(angles)))
        X=np.column_stack((a[:,:2],dirs*a[:,2:3]))
        d=X[self.i]-X[self.j]
        sig=np.maximum(0,(d*d).sum(axis=1)-1.)
        delta=X[::2]-X[1::2]
        short=np.minimum(0,(delta*delta).sum(axis=1)-target)
        norm=(X*X).sum(axis=1)
        outside=np.maximum(0,norm-self.r)
        gap=np.maximum(0,norm[:,None]+self.r-2*X[:,:2]@self.p.T-1.)
        owner=np.maximum(0,(X[self.t,:2]@self.p.T)-(X[self.t,:2]*self.v).sum(axis=1)[:,None]+self.safe)
        owner[np.arange(2*self.m),np.repeat(self.own,2)]=0
        order=a[:,3].reshape(-1,6)
        seams=np.maximum(0,order[:,:-1]-order[:,1:]+.00001)
        low=np.minimum(0,a[:,2]-self.g)
        if self.cover:
            ends=np.maximum(0.,order[:,-1]-2*pi+2*pi/self.m-np.roll(order[:,0],1)+.00001)
            starts=-np.roll(ends,-1)
        else:
            ends=np.maximum(0,order[:,-1]-2*pi+.00001)
            starts=np.minimum(0,order[:,0]-.00001)
        cost=sum(float((q*q).sum()) for q in (sig,short,outside,gap,owner,seams,low,ends))
        if not self.cover:cost+=float(starts@starts)
        grad=X*(outside+gap.sum(axis=1))[:,None]
        grad[:,:2]-=gap@self.p
        grad[self.t,:2]+=.5*(owner@self.p-owner.sum(axis=1)[:,None]*self.v)
        grad[::2]+=short[:,None]*delta
        grad[1::2]-=short[:,None]*delta
        active=sig>0
        vals=d[active]*sig[active,None]
        np.add.at(grad,self.i[active],vals)
        np.add.at(grad,self.j[active],-vals)
        ang=(grad[:,3]*X[:,2]-grad[:,2]*X[:,3]).reshape(-1,6)
        ang[:,:-1]+=.5*seams
        ang[:,1:]-=.5*seams
        ang[:,0]+=.5*starts;ang[:,-1]+=.5*ends
        return .25*cost,np.column_stack((grad[:,:2],(grad[:,2:]*dirs).sum(axis=1)+.5*low,ang.ravel())).ravel()

    def solve(self,seed:int)->tuple[float,A]:
        z=self.init(seed)
        self.assign(z)
        res=minimize(self.loss,z,args=(.99994,),jac=True,method="L-BFGS-B",options={"maxiter":900,"maxcor":20,"ftol":1.e-19,"gtol":1.e-10})
        return float(res.fun),res.x

if __name__=="__main__":
    for m in (2,3,4,6,8):
        for j,ex in [(0,1),(3,0)]:
            obj=Mesh(R[j],ex,m)
            best=1.
            for k in range(12):
                val,z=obj.solve(600+k)
                print(m,j,ex,k,val,*obj.own,flush=True)
                if val<best:
                    best=val
                    np.savetxt(f"work/{m}-{j}.candidate",z)
                if val<1.e-16:break
