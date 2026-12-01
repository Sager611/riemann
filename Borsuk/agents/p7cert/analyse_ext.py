import json, sys, glob, numpy as np
np.set_printoptions(precision=5, suppress=True, linewidth=150)
for fn in sys.argv[1:]:
    d = json.load(open(fn)); P = np.array(d['P']); lam = np.array(d['lam']); x = np.array(d['x']); y = np.array(d['y']); rho = d['rho']
    print('==', fn, 'rho', rho, 'val', d['val'])
    E = np.linalg.norm(P[:, None] - P[None], axis=2)
    print('edges\n', E)
    print('lam', lam, ' sum lam p', np.linalg.norm(lam @ P), '|p|^2', np.sum(P**2, 1))
    for nm, z in (('x', x), ('y', y)):
        print(nm, '|z|^2', z @ z, 'dist to p_j', np.linalg.norm(z - P, axis=1), 'cell <z,p1-pj>', (P[0] - P[1:]) @ z)
    print('|x-y|', np.linalg.norm(x - y), '<x,y>', x @ y)
