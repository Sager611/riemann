import numpy as np, glob
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
for f in sorted(glob.glob('Borsuk/agents/cex4/fams/rand_M*_s*.npy')):
    if f.endswith('_U.npy'): continue
    F = np.load(f); np.save(f.replace('.npy', '_awsU.npy'), np.array([V5 @ q.T for q in F]))
print('ok')
