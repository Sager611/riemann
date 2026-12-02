import numpy as np
import fixed_test as ft
rng=np.random.default_rng(3); ft.rng=rng
Y = np.vstack([ft.sample_sphere(20000), ft.sample_contact_spheres(20000), ft.sample_shell(20000,0.0)])
P=ft.P; R=ft.R
# arc points of R_T: z = p_k - u, u on arc A_k (geodesic from p_k-p_j to p_k-p_l)
Z=[]
for k in range(3):
    j,l=[i for i in range(3) if i!=k]
    a=P[k]-P[j]; b=P[k]-P[l]
    for t in np.linspace(0,1,201):
        u=(1-t)*a+t*b; u/=np.linalg.norm(u); Z.append(P[k]-u)
Z=np.array(Z)
D=np.concatenate([np.sqrt(((Y[i:i+500,None,:]-Z[None])**2).sum(-1)).max(1) for i in range(0,len(Y),500)])
print('max dist from Omega3 samples to R_T arcs:', D.max())
