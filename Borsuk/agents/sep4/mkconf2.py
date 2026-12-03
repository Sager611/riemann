"""mkconf2.py (agent sep4): near three-contact degenerations with a LIGHT fourth contact at controlled distance from a heavy one.
Crux triangle p_k = sqrt r * normalize(cos t_k, sin t_k, -eps) (t_k = 0, 120, 240 deg) tilted slightly below the plane x3 = 0;
light contact p_3 = sqrt r (cos az cos el, sin az cos el, sin el) above it, with el chosen so that its distance to the nearest
heavy contact is D (0.52 = just above the clustering threshold 1/2, 0.6, 0.75); az = 0 (towards p_0) or 60 deg (towards the
p_0 p_1 edge).  eps sets the light weight.  Also random configurations with r in [0.33, 0.3649] (perturbed regular).
Writes conf/lite_*.json and conf/rhi_*.json."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'conf')


def weights(P):
    A = np.vstack([P.T, np.ones(4)]); b = np.zeros(5); b[-1] = 1
    lam = np.linalg.lstsq(A, b, rcond=None)[0]
    return lam, np.allclose(A @ lam, b)


def save(name, r, P, note):
    P = np.array(P, float); lam, ok = weights(P)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
    if not ok or (lam <= 0).any() or D.max() > 1 + 1e-12 or not np.allclose((P * P).sum(1), r):
        print('skip', name, np.round(lam, 4), D.max()); return
    json.dump({'r': r, 'P': P.tolist(), 'weights': lam.tolist(), 'dmin': float(D[np.triu_indices(4, 1)].min()), 'note': note}, open(os.path.join(OUT, name + '.json'), 'w'))
    print(name, np.round(lam, 4), round(float(D[np.triu_indices(4, 1)].min()), 4))


for r in (0.31, 0.33):
    R = np.sqrt(r)
    for az in (0.0, 60.0):
        for Dt in (0.52, 0.6, 0.75):
            # light contact direction u(el); nearest heavy contact is p_0 (az 0) or p_0/p_1 (az 60)
            best = None
            for el in np.linspace(0.01, 1.5, 3000):
                u = np.array([np.cos(np.radians(az)) * np.cos(el), np.sin(np.radians(az)) * np.cos(el), np.sin(el)])
                d = R * np.linalg.norm(u - np.array([1, 0, 0]))
                if best is None or abs(d - Dt) < best[0]:
                    best = (abs(d - Dt), el)
            el = best[1]
            for eps in (0.003, 0.03):
                H = [R * np.array([np.cos(t), np.sin(t), -eps]) / np.linalg.norm([np.cos(t), np.sin(t), -eps]) for t in (0, 2 * np.pi / 3, 4 * np.pi / 3)]
                u = np.array([np.cos(np.radians(az)) * np.cos(el), np.sin(np.radians(az)) * np.cos(el), np.sin(el)])
                P = [np.r_[h, 0] for h in H] + [np.r_[R * u, 0]]
                save('lite_%.2f_az%02d_d%.2f_e%g' % (r, az, Dt, eps), r, P, 'near 3-contact degeneration, light contact at distance ~D from a heavy one')
rng = np.random.default_rng(11); i = 0; tries = 0
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
while i < 8 and tries < 100000:
    tries += 1
    r = rng.uniform(0.33, 0.3649); Z = V + rng.normal(size=(4, 3)) * 0.25; Z /= np.linalg.norm(Z, axis=1)[:, None]
    P = np.hstack([Z * np.sqrt(r), np.zeros((4, 1))]); lam, ok = weights(P)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
    if D.max() > 1 or not ok or (lam <= 0.02).any():
        continue
    save('rhi_%02d' % i, r, P, 'random admissible configuration, r in [0.33, 0.3649]'); i += 1
