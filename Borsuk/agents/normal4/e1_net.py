# e1_net.py N OUT : a finite net of the rotated Reuleaux crux body K_E1 (SINGULAR.md s6), contacts first
import numpy as np, sys
rng = np.random.default_rng(3); R = 1/np.sqrt(3); N = int(sys.argv[1])
def s2(n): d = rng.normal(size=(n, 3)); return d / np.linalg.norm(d, axis=1, keepdims=True)
P = [np.array([R, 0, 0, 0]), np.array([-R/2, 0.5, 0, 0]), np.array([-R/2, -0.5, 0, 0])]
pts = list(P)
# S: (-R/2, w/2)
for w in s2(N): pts.append(np.r_[-R/2, w / 2])
# side surface: meridian arc from p1=(R,0) to p2=(-R/2,1/2) centred at p3=(-R/2,-1/2): (t,s) = p3 + (cos a, sin a), a in [30,90] deg
for w in s2(N):
    a = np.radians(rng.uniform(30, 90)); t, s_ = -R/2 + np.cos(a), -0.5 + np.sin(a)
    pts.append(np.r_[t, s_ * w])
# bottom face: p1 + v, v in cap(-e1, 30 deg) (unit sphere around p1)
for w in s2(N):
    g = np.radians(rng.uniform(0, 30)); pts.append(np.r_[R - np.cos(g), np.sin(g) * w])
# interior points (radius < 1 - R)
for _ in range(N):
    v = rng.normal(size=4); v /= np.linalg.norm(v); pts.append(v * (1 - R) * rng.uniform(0, 1) ** 0.25)
X = np.array(pts)
D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); print('n', len(X), 'diam', D.max(), 'maxnorm', np.linalg.norm(X, axis=1).max(), R)
np.save(sys.argv[2], X)
