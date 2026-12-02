import numpy as np, sys
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
np.set_printoptions(precision=6, suppress=True)
print(np.__version__); print(V5)
