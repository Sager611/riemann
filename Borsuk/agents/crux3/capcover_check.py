import numpy as np
rng = np.random.default_rng(1)
# regular tetrahedron directions in H = R^3 x {0}
T = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)/np.sqrt(3)
s = np.sqrt(2/9)
def label(U):
    lab = np.empty(len(U), int)
    bot = U[:,3] <= -s
    lab[bot] = 4
    p = U[:, :3] @ T.T
    lab[~bot] = np.argmax(p[~bot], 1)
    return lab
N = 400000
U = rng.normal(size=(N,4)); U /= np.linalg.norm(U,axis=1,keepdims=True)
L = label(U)
worst = 1.0
for k in range(5):
    V = U[L==k]
    # min inner product within class: sample pairs + local refinement via sorting by projection
    m = 1.0
    for trial in range(30):
        d = rng.normal(size=4); d/=np.linalg.norm(d)
        pr = V@d
        a = V[np.argmax(pr)]; 
        ip = V@a; m = min(m, ip.min())
    # better: exhaustive over subsample
    W = V[rng.choice(len(V), size=min(len(V),6000), replace=False)]
    G = W@W.T
    m = min(m, G.min())
    print(k, len(V), 'min inner', round(float(m),5), 'angle', round(float(np.degrees(np.arccos(m))),3))
    worst = min(worst, m)
print('max angular diameter (sampled) %.3f deg; predicted %.3f' % (np.degrees(np.arccos(worst)), np.degrees(np.arccos(-5/9))))
print('simplex %.3f' % np.degrees(np.arccos(-2/3)))
