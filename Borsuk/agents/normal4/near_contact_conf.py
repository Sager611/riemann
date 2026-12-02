import numpy as np, subprocess, os
import fixed_test as ft
rng=np.random.default_rng(9); ft.rng=rng
def near(k, t, N):
    out=[]
    while sum(len(o) for o in out)<N:
        Y=ft.P[k]+t*ft.unit(20*N); out.append(Y[ft.in_omega(Y)])
    return np.vstack(out)[:N]
for t in [1e-3, 1e-2, 5e-2]:
    A=near(0,t,150); B=near(1,t,150)
    X=np.vstack([A,B])
    E=ft.conflicts(X,'nc')
    cross=[(int(i),int(j),f) for i,j,v,f in E if (i<150)!=(j<150)]
    nfar=sum(1 for c in cross if c[2]==1)
    d=np.linalg.norm(A[:,None,:]-B[None],axis=2)
    print(f"t={t}: cross pairs {150*150}, conflicts {len(cross)} (far {nfar}), pairs at dist>=1: {(d>=1).sum()}")
