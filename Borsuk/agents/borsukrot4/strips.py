"""Numerical four-strip test on the bisector torus; no interpolation claim."""
from math import pi
import sys
import numpy as np
from phases import family, torus, cost


def test(r: float,n: int) -> None:
    labels = [5,7,13,9]
    z = family(r)
    d = 2*pi*np.arange(n)/n
    for i,k in enumerate(labels):
        for j,h in enumerate(labels[i:],i):
            a = (j-i)*pi/2+np.linspace(-pi/2,pi/2,n//2+1)
            best = (-1.,0.,0.)
            for e in a:
                g = torus(d,np.full(n,e))
                y = (z[h].reshape(-1,4) @ g.transpose(0,2,1)).reshape(n,-1,2,4)
                c = cost(z[k:k+1],y).min(axis=(1,2))
                best = max(best,(float(c.max()),float(d[c.argmax()]),float(e)))
            print(k,h,*[round(x,7) for x in best])


if __name__=='__main__':
    test(float(sys.argv[1]),int(sys.argv[2]))
