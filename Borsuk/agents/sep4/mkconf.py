"""mkconf.py (agent sep4): Open4 contact configurations for the pool CEGAR -> conf/*.json ({'r', 'P' (4 x 4 floats), 'note'}).
reg_<r>: regular tetrahedron of contacts in V = R^3 x {0}; short_<r>, neardeg, pyr: crux3/out/body4_*.json; pole_<r>_<nu>: crux
triangle tilted below the equator, light fourth contact (weight nu) at the pole; rnd_<i>: random admissible configurations."""
import json, os, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'conf'); os.makedirs(OUT, exist_ok=True)
C3 = os.path.join(HERE, '..', 'crux3', 'out')


def save(name, r, P, note):
    P = np.array(P, float)
    assert np.allclose((P * P).sum(1), r, atol=1e-9), name
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); assert D.max() <= 1 + 1e-12, (name, D.max())
    A = np.vstack([P.T, np.ones(4)]); b = np.zeros(5); b[-1] = 1; lam = np.linalg.lstsq(A, b, rcond=None)[0]
    assert (lam > 0).all() and np.allclose(A @ lam, b), (name, lam)
    json.dump({'r': r, 'P': P.tolist(), 'weights': lam.tolist(), 'dmin': float(D[np.triu_indices(4, 1)].min()), 'note': note}, open(os.path.join(OUT, name + '.json'), 'w'))


V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
for r in (0.302, 0.31, 0.32, 1 / 3, 0.34, 0.35, 0.36, 0.3649):
    save('reg_%.4f' % r, r, np.hstack([V * np.sqrt(r), np.zeros((4, 1))]), 'regular contacts')
for f in sorted(glob.glob(os.path.join(C3, 'body4_short_0.3*_s.json'))) + [os.path.join(C3, 'body4_neardeg.json'), os.path.join(C3, 'body4_pyr_l0.04.json')]:
    D = json.load(open(f)); nm = os.path.basename(f)[6:-5]
    save(nm, float(D['r']), D['P'], 'crux3 ' + os.path.basename(f))
for r in (0.31, 0.32, 1 / 3 - 1e-4):
    for nu in (0.01, 0.05):
        # p_k = sqrt r (cos t_k cos f, sin t_k cos f, -sin f, 0), p_3 = sqrt r e_3; nu = 3 sin f / (3 + 3 sin f)
        s = nu / (1 - nu) / 1.0; sf = s / 3 * 1.0
        sf = nu / (3 * (1 - nu)); cf = np.sqrt(1 - sf * sf)
        P = [[np.sqrt(r) * np.cos(t) * cf, np.sqrt(r) * np.sin(t) * cf, -np.sqrt(r) * sf, 0] for t in (0, 2 * np.pi / 3, 4 * np.pi / 3)] + [[0, 0, np.sqrt(r), 0]]
        save('pole_%.4f_%g' % (r, nu), r, P, 'tilted crux triangle + light pole contact')
for r in (0.31, 0.33, 0.35):
    for d in (0.3, 0.51, 0.6, 0.75):
        # p_0, p_1 = sqrt r (cos a, +-sin a, 0) at distance d; p_2, p_3 = sqrt r (-cos b, 0, +-sin b)
        R0 = np.sqrt(r); sa = d / (2 * R0); ca = np.sqrt(1 - sa * sa)
        cbmax = (1 / (2 * r) - 1) / ca; sbmax = 1 / (2 * R0)
        bmin = np.arccos(min(1.0, cbmax)); bmax = np.arcsin(min(1.0, sbmax))
        if bmin > bmax:
            continue
        b = (bmin + bmax) / 2
        P = [[R0 * ca, R0 * sa, 0, 0], [R0 * ca, -R0 * sa, 0, 0], [-R0 * np.cos(b), 0, R0 * np.sin(b), 0], [-R0 * np.cos(b), 0, -R0 * np.sin(b), 0]]
        save('pair_%.2f_%.2f' % (r, d), r, P, 'two contacts at distance d (clustering boundary 1/2)')
rng = np.random.default_rng(7); i = 0
while i < 12:
    r = rng.uniform(0.302, 0.3649); Z = rng.normal(size=(4, 3)); Z /= np.linalg.norm(Z, axis=1)[:, None]; P = np.hstack([Z * np.sqrt(r), np.zeros((4, 1))])
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
    if D.max() > 1:
        continue
    A = np.vstack([P.T, np.ones(4)]); b = np.zeros(5); b[-1] = 1; lam = np.linalg.lstsq(A, b, rcond=None)[0]
    if not (lam > 0.02).all() or not np.allclose(A @ lam, b):
        continue
    save('rnd_%02d' % i, r, P, 'random admissible configuration'); i += 1
print(sorted(os.listdir(OUT)))
