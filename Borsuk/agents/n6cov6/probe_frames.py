"""Numerical falsifier for a simultaneous two-loan relaxation."""

import numpy as np
from check import CHAIN, make_chain
from frame_replay import fan, winners
from numpy.typing import NDArray
from pair_check import CAPS, FANS, means, submask

type Array = NDArray[np.float64]


def trial() -> None:
    points = make_chain(CHAIN, shorten=False)
    keep = (0, *CAPS)
    cent = means(points)
    fans = tuple(fan(q) for q in FANS)
    fs = np.array(fans, dtype=float)
    vs = np.array([[w[0] for w in winners(points, f)] for f in fans], dtype=np.int64)
    rng = np.random.default_rng(662635)
    n = rng.normal(size=(180_000, 3, 3))
    n /= np.linalg.norm(n, axis=2)[:, :, None]
    a, b, c = (n[:,i] for i in range(3))
    g = np.sum(a*b,axis=1) <= -1/(2*np.sqrt(3))
    g &= np.sum(b*c,axis=1) <= -1/(2*np.sqrt(3))
    g &= np.sum(c*a,axis=1) <= -1/(2*np.sqrt(3))
    sub = {m: tuple(j for j in CAPS if submask(j,m)) for m in keep}
    aa = np.array([cent[j][0][3:] for j in CAPS],dtype=float)
    rr = np.array(tuple(CAPS.values()),dtype=float)/1000
    mx = dict(zip(CAPS,range(len(CAPS)),strict=True))
    tris = n[g][:6000]
    for tri in tris:
        w = (tri @ fs.transpose(0,2,1)).argmax(axis=2).T
        cut = tri @ aa.T <= rr[None,:]
        el = [tuple(m for m in keep if all(cut[i,mx[s]] for s in sub[m])) for i in range(3)]
        el = [tuple(m for m in row if all(t == m or not submask(m,t) for t in row)) for row in el]
        safe = []
        for i,row in enumerate(el):
            ww = w[i]
            safe.append(np.array([(ww != 0) & np.all((ww[:,None] != vs) | np.array([not (m & (1<<k)) for k in range(6)]),axis=1) for m in row]))
        f01, f02, f12 = (np.any(safe[i][:,None,:] & safe[j][None,:,:] & (w[i] != w[j])[None,None,:],axis=2) for i,j in ((0,1),(0,2),(1,2)))
        bad = np.argwhere(~(f01[:,:,None] | f02[:,None,:] | f12[None,:,:]))
        if bad.size:
            print("first relaxed dead triple",tri,tuple(row[int(k)] for row,k in zip(el,bad[0],strict=True)))
            return
    print("sample passed only", len(tris))


if __name__ == '__main__':
    trial()
