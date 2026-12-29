"""Coarse solver brackets. U and ? are not certified lower bounds."""
from cuts import S,cuts,sample,inside
from graph import distances,colorable
import time

for c in cuts:
    pts=sample(c,1500,29)
    inside(c,pts)
    d=distances(pts)
    for t in (9800,9600,9400):
        time0=time.process_time()
        state,k,e,b=colorable(d-3*(t*S//10000)**2,0,30000)
        print(c.name,t,state,k,e,b,round(time.process_time()-time0,3),flush=True)
        if state!="S":break
