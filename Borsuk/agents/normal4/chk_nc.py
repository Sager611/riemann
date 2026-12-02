import numpy as np
# regular simplex in R^4: v_i unit, <v_i,v_j> = -1/4
E = np.eye(5) - 1/5; U,S,Vt = np.linalg.svd(E); V = U[:,:4]*np.sqrt(S[:4]); V /= np.linalg.norm(V,axis=1,keepdims=True)
print('gram', np.round(V@V.T,4)[0])
w = V[3]+V[4]; w/=np.linalg.norm(w)
A = [(-V[k]) - ((-V[k])@w)*w for k in range(3)]; A=[a/np.linalg.norm(a) for a in A]
print('a_k angles', [round(np.degrees(np.arccos(A[i]@A[j])),3) for i,j in [(0,1),(0,2),(1,2)]])
print('angle(a_k, -v_k)', [round(np.degrees(np.arccos(A[k]@(-V[k]))),3) for k in range(3)])
print('<-v4,a_k>', [round((-V[3])@A[k],6) for k in range(3)])
# sample T_k = {x : <x,v_k> <= <x,v_j> forall j}
rng=np.random.default_rng(1); X=rng.normal(size=(2000000,4)); X/=np.linalg.norm(X,axis=1,keepdims=True)
D = X@V.T; lab = np.argmin(D,1)
for k in range(3):
    Tk = X[lab==k]
    ang = np.degrees(np.arccos(np.clip(Tk@A[k],-1,1)))
    print(f'T_{k+1}: max angle from p_k^ = {ang.max():.3f}  (samples {len(Tk)}), min depth check: p_k in T_k?', np.argmin(A[k]@V.T)==k)
# also: Voronoi radius check: max angle from incenter -v_k over T_k
for k in range(1):
    Tk = X[lab==k]; print('max angle from incenter', np.degrees(np.arccos(np.clip(Tk@(-V[k]),-1,1))).max())
