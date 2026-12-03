
import numpy as np, math
from scipy.optimize import minimize
# spherical triangle with vertices a,b,c on S^2, <a,b>=<b,c>=<a,c>=-1/3 (Voronoi piece of the regular tetrahedron)
t = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)/math.sqrt(3)
V = -t[1:4]   # Voronoi region of t[0] has vertices -t[1],-t[2],-t[3]
print("vertex dots:", V@V.T)
def pt(w):
    w = np.abs(w); x = w@V; return x/np.linalg.norm(x)
best = -1
rng = np.random.default_rng(0)
for k in range(300):
    z0 = rng.random(6)
    f = lambda z: float(pt(z[:3]) @ pt(z[3:]))
    r = minimize(f, z0, method='Nelder-Mead', options={'maxfev':4000,'xatol':1e-10,'fatol':1e-12})
    ang = math.degrees(math.acos(max(-1,min(1,r.fun))))
    best = max(best, ang)
print("max angular distance inside the triangle: %.6f deg ; arccos(-1/sqrt3) = %.6f deg" % (best, math.degrees(math.acos(-1/math.sqrt(3)))))
print("chord for radius 1/2:", math.sin(math.radians(best)/2), " sqrt((3+sqrt3)/6) =", math.sqrt((3+math.sqrt(3))/6))
# also check that the region is exactly the Voronoi cell of t0 (points closer to t0 than to t1..t3)
X = np.array([pt(rng.random(3)) for _ in range(20000)])
d = X@t.T
print("all sampled points of the triangle lie in the Voronoi cell of t0:", bool(np.all(d[:,0] >= d[:,1:].max(1)-1e-12)))

