import sys, numpy as np
sys.path.insert(0, "Borsuk/agents/cap2")
from hopfcap_E import V, IL, haar, cone_rows, best_cos
r = 1/3
c = np.sqrt(r - 0.25); rho = np.arctan(1/(2*c))
Mx = c*IL + 0.5*np.eye(4); My = c*IL - 0.5*np.eye(4)
rng = np.random.default_rng(11)
# hopfcap_2000.out ran r values in order 0.314,0.316,0.318,0.32,1/3 each with a fresh rng(seed=11): replicate the 1/3 stream
worst = []
for it in range(2000):
    Q = haar(rng); W = V @ Q.T
    bcs = [best_cos(cone_rows(W, k, Mx, My)) for k in range(5)]
    nb = sum(b >= np.cos(rho) - 1e-12 for b in bcs)
    if nb == 0:
        ang = [np.degrees(np.arccos(min(1, b))) if b > -1.5 else None for b in bcs]
        print("rotation", it, "no bad cell; angle(1, K_k) per cell (deg):", ang, " rho =", np.degrees(rho))
        np.save("Borsuk/agents/cap2/hopfcap_goodQ.npy", Q)
print("done")
