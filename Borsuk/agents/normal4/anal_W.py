import numpy as np, sys
import fixed_test as ft
W = np.load(sys.argv[1])
r=ft.r; P=ft.P
n0 = 303
X = W[n0:]
s2 = np.sum(X*X,1)
dk = np.sqrt(np.sum((X[:,None,:]-P[None])**2,2))
onsph = np.abs(s2-r)<1e-9
oncs = np.any(np.abs(dk-1)<1e-9,1)
print('added', len(X), 'sphere', onsph.sum(), 'contact-sphere', oncs.sum(), 'interior', (~onsph & ~oncs).sum())
inter = X[~onsph & ~oncs]
print('interior |y|^2 quantiles', np.quantile(np.sum(inter*inter,1), [0,.1,.5,.9,1]).round(3))
# W-plane barycentric-ish: projection onto contact plane, b = (x3,x4)
b = np.linalg.norm(X[:,2:],axis=1)
print('|b| quantiles', np.quantile(b,[0,.1,.5,.9,1]).round(3))
print('min dist to contacts quantiles', np.quantile(dk.min(1),[0,.1,.5,.9,1]).round(3))
