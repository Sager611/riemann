"""One prescribed bridge, two E-arm implication paths, continuous fits only."""

import json
from itertools import combinations

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

import polar_check as p
from check import EDGES, ROOT, active_rule, canonical

Arr = NDArray[np.float64]
RAW = tuple((*p.sphere(p.row(v)), p.Q(0)) for v in p.CHARTS)
Q, S = canonical(RAW, 3*p.R1)
KEY, SITES = active_rule(S)
P0 = np.asarray(Q, dtype=float)[:, :3]
M = np.asarray(SITES, dtype=float)[1:]
ORDER = np.argsort(np.asarray(S, dtype=float))
PAIR = np.array(EDGES)
FAC = np.array([tuple(j for j in range(4) if j != i) for i in range(4)])
N = np.cross(P0[FAC[:,1]]-P0[FAC[:,0]], P0[FAC[:,2]]-P0[FAC[:,0]])
SIGN = np.sign((N*(P0-P0[FAC[:,0]])).sum(axis=1))
SEED = np.asarray(p.payload(), dtype=float)
R0 = float(p.Q(147,250)**2)
EL = np.array((0,3,3,0,2,1,1,2))
ALT = np.array([[j for j in range(4) if j != i] for i in EL])
ROWS = np.arange(8)
A = ((0,1),(0,2),(1,2),(0,3))
B = ((4,5),(4,6),(5,6),(4,7),(3,7))
NONE = np.array([e for e in combinations(range(9),2) if e not in A+B])
IS_CROSS = (NONE[:,0] < 4) & (NONE[:,1] >= 4) & (NONE[:,1] < 8)
FAR2 = float(p.T)**2
MID = (1 + FAR2)/2


def values(x: Arr, q: Arr) -> Arr:
    return -(x[:,:3]@(q[1:]-q[0]).T)@M[:,:3].T+x[:,3:4]*M[:,3]+M[:,4]


def twist() -> Arr:
    q = np.c_[P0, np.zeros(4)]*np.sqrt(R0)
    ix = np.argsort(values(q, q[:,:3]).argmax(axis=1))
    left, _, right = np.linalg.svd(P0[ix].T @ P0[ix[[2,3,0,1]]])
    return np.c_[SEED[:4,:3]@left@right, -SEED[:4,3]]


def trial(fixed: bool, start: Arr, incumbent: Arr | None = None) -> tuple[float, Arr] | None:
    ar = np.array(B if fixed else A+B)

    def frame(v: Arr) -> tuple[Arr,Arr,float]:
        if fixed:
            return np.vstack((SEED[:4],v[:-1].reshape(4,4),SEED[-1:])), P0*np.sqrt(R0), R0
        shape = v[-14:-2].reshape(4,3)
        q = shape*np.sqrt(v[-2])/np.linalg.norm(shape,axis=1)[:,None]
        return np.vstack((v[:-14].reshape(8,4), SEED[-1:])),q,float(v[-2])

    def eq(v: Arr) -> Arr:
        x,_,_=frame(v)
        return ((x[ar[:,0]]-x[ar[:,1]])**2).sum(axis=1)-MID

    def gaps(v: Arr, diagnose: bool=False) -> Arr:
        x,q,r=frame(v)
        sc=values(x[:8],q)
        near=((x[NONE[:,0]]-x[NONE[:,1]])**2).sum(axis=1)
        slack=[np.array([x[3,3],-x[7,3]]), .5-x[:,3], r-(x*x).sum(axis=1),
               (sc[ROWS,EL][:,None]-sc[ROWS[:,None],ALT]).ravel(),
               (1-((x[:,None,:3]-q)**2).sum(axis=2)-x[:,3:4]**2).ravel(),
               np.where(IS_CROSS,FAR2,1)-near]
        if not fixed:
            ed=((q[PAIR[:,0]]-q[PAIR[:,1]])**2).sum(axis=1)
            ns=SIGN[:,None]*np.cross(q[FAC[:,1]]-q[FAC[:,0]], q[FAC[:,2]]-q[FAC[:,0]])
            h=-(ns*q[FAC[:,0]]).sum(axis=1)
            vol=(ns*(q-q[FAC[:,0]])).sum(axis=1)
            slack.extend([1-ed,-np.diff(ed[ORDER]),vol-.05,h-.2*vol,h-.14*np.linalg.norm(ns,axis=1)])
        if diagnose:
            return np.array([a.min() for a in slack])
        return np.concatenate(slack)-v[-1]

    seed=numerical_start(start, fixed, incumbent)
    res=minimize(lambda s:-s[-1],seed,method='SLSQP',
                 constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':gaps}],
                 bounds=([(-1,1)]*16+[(-.8,.4)] if fixed else
                         [(-1,1)]*32+[(-1.2,1.2)]*12+[(.34,.355),(-.8,.4)]),
                 options={'maxiter':220,'ftol':1e-11})
    if max(abs(eq(res.x)))>1e-7 or min(gaps(res.x))<-1e-7:
        return None
    print('group minimums',gaps(res.x,True).round(6).tolist(),flush=True)
    return float(res.x[-1]),res.x


def numerical_start(start: Arr, fixed: bool, incumbent: Arr | None) -> Arr:
    if fixed:
        return np.r_[start.ravel(),-.25]
    if incumbent is not None:
        start=incumbent[:-1].reshape(4,4)
    return np.r_[SEED[:4].ravel(),start.ravel(),P0.ravel(),R0,-.2]


if __name__=='__main__':
    start=twist()
    fixed=trial(True,start)
    print('fixed',None if fixed is None else fixed[0],flush=True)
    if fixed is not None and fixed[0]>2e-6:
        data=np.r_[SEED[:4].ravel(),fixed[1][:-1],P0.ravel(),R0,fixed[0]]
        (ROOT/'one_bridge_seed.local.json').write_text(json.dumps(data.tolist()))
    else:
        for k in range(2):
            if k==1:
                start=start.copy()
                start[:,:3]+=np.random.default_rng(218).normal(0,.08,(4,3))
            result=trial(False,start,None if k or fixed is None else fixed[1])
            print('joint',k,None if result is None else (result[0],result[1][-2]),flush=True)
            if result is not None and result[0]>2e-6:
                (ROOT/'one_bridge_seed.local.json').write_text(json.dumps(result[1].tolist()))
                break
