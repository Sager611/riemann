# rho_arc.py -- U-family fitting radius for geodesic arcs (1-dim cells) and 2-dim discs
import numpy as np, sys
from ufamily import V, f
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def exitt(c, d, k, tmax=np.pi/2):
    if f(c,k) >= 0: return 0.0
    if f(np.cos(tmax)*c+np.sin(tmax)*d, k) < 0:
        # check intermediate points coarse
        ts = np.linspace(0,tmax,40)
        bad = [t for t in ts if f(np.cos(t)*c+np.sin(t)*d,k) >= 0]
        if not bad: return tmax
        hi = bad[0]
    else:
        ts = np.linspace(0,tmax,40)
        bad = [t for t in ts if f(np.cos(t)*c+np.sin(t)*d,k) >= 0]; hi = bad[0]
    lo = 0.0
    for _ in range(30):
        mid=(lo+hi)/2
        if f(np.cos(mid)*c+np.sin(mid)*d,k) >= 0: hi=mid
        else: lo=mid
    return hi
def arcfit(c, d):
    return max(min(exitt(c,d,k), exitt(c,-d,k)) for k in range(5))
def tangent(c):
    d = rng.normal(size=4); d -= (d@c)*c; return d/np.linalg.norm(d)
mid12 = (V[0]+V[1])/np.linalg.norm(V[0]+V[1])
# arcs through the edge midpoint, all directions
vals = [np.degrees(arcfit(mid12, tangent(mid12))) for _ in range(300)]
print('arcs centred at edge midpoint: min fit radius over 300 dirs = %.3f deg, median %.2f' % (min(vals), np.median(vals)), flush=True)
# global random search for the worst (c,d)
best = (9, None)
for _ in range(1500):
    c = rng.normal(size=4); c/=np.linalg.norm(c); d = tangent(c)
    v = arcfit(c,d)
    if v < best[0]: best = (v, (c,d))
print('worst random arc fit radius: %.3f deg' % np.degrees(best[0]), flush=True)
c, d = best[1]; cur = best[0]; step = 0.05
for it in range(200):
    c2 = c + step*rng.normal(size=4); c2/=np.linalg.norm(c2)
    d2 = d + step*rng.normal(size=4); d2 -= (d2@c2)*c2; d2/=np.linalg.norm(d2)
    v = arcfit(c2,d2)
    if v < cur: c, d, cur = c2, d2, v
    if it % 50 == 49: step /= 2
print('refined worst arc fit radius: %.3f deg' % np.degrees(cur), 'f(c)=', np.degrees([f(c,k) for k in range(5)]).round(1), flush=True)
