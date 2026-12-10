"""Numerical placement pilot for the smallest triangle attachment."""

from itertools import combinations, product

import numpy as np
from check import CHAIN, H, make_chain
from numpy.typing import NDArray
from scipy.optimize import least_squares

type A = NDArray[np.float64]


def main() -> None:
    b = np.array(make_chain(CHAIN, shorten=False), dtype=float)
    h = np.array(H, dtype=float)
    mask = (17, 36, 21)
    mark = np.array([[(m >> i) & 1 for i in range(6)] for m in mask], dtype=bool)
    edges = tuple(combinations(range(3), 2))
    ii, jj = zip(*edges, strict=True)
    flags = (None, (0,0,0), (1,1,1), (2,2,2), (3,3,3), (0,1,2))
    v0 = np.array(((.222, -.681, .698), (-.921, .217, -.324), (.642, .479, -.599)))
    v0 /= np.linalg.norm(v0, axis=1)[:,None]
    rng = np.random.default_rng(184027)
    best = (float('inf'), (0,0,0), np.zeros((3,6)))
    found = 0
    for lab in flags:
        for k in range(3):
            init = np.column_stack((np.zeros((3,3)),.54*v0))
            if k:
                init += rng.normal(0,.12,init.shape)

            def res(flat: A) -> A:
                a = flat.reshape(3,6)
                n2 = np.sum(a*a, axis=1)
                c = a[:,:3] @ h.T
                cross = np.sum((a[:, None, :] - b[None, :, :])**2, axis=2)-1
                tri = np.sum((a[ii,:]-a[jj,:])**2,axis=1)-1
                z = np.maximum(c.max(axis=1,keepdims=True)-c,0)
                near = np.array([z[i,l] for l,(i,j) in zip(lab,edges,strict=True)] + [z[j,l] for l,(i,j) in zip(lab,edges,strict=True)]) if lab is not None else np.zeros(0)
                return np.concatenate((tri,cross[mark],np.maximum(cross[~mark],0),np.maximum(n2-3/8,0),np.maximum(n2[:,None]-5/8-c/np.sqrt(2),0).ravel(),near))

            out = least_squares(res, init.ravel(), max_nfev=80, gtol=1e-10)
            err = float(np.linalg.norm(res(out.x)))
            if err < best[0]:
                best = (err,lab,out.x.reshape(3,6))
            if err < 1e-7:
                found += 1
    print('placements with residual <1e-7:',found,'/',3*len(flags))
    print('best residual, edge contact indices:', best[:2]); print(best[2])
    print('direction agreement with initial triple', np.sum(best[2][:,3:]*v0,axis=1)/np.linalg.norm(best[2][:,3:],axis=1))


if __name__ == '__main__':
    main()
