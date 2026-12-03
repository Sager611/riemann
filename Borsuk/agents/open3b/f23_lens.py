"""f23_lens.py - single 'lens-star' units against F23 (open3b, P-F23): y (from nc_lens_Y.npy) plus NP sampled partners y − u, u in its
crux lens L(y) (exact unit pairs: the directions u are witnessed normals of y in any crux body containing the unit).  For each unit and each
free contact k0: the fraction of φ (grid STEP) where y's witnessed cell (sampled lens directions + ŷ if |y| = R) fits no O of F23.
Usage: f23_lens.py NU NP STEP"""
import sys, os, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
exec(open('Borsuk/agents/open3b/f23.py').read().split('# test bodies')[0].replace('STEP, NA = float(sys.argv[1]), int(sys.argv[2])', 'STEP = 0; NA = 0'))
NU, NPS, STEP = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); rng = np.random.default_rng(4)
Y = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy')
Y = Y[np.linalg.norm(Y, axis=1) >= 0.55][:NU]
import os
if os.environ.get('TOP'):
    B = np.load('Borsuk/agents/open3b/out/f23_lens_blocked.npy'); top = np.argsort(-B.mean(2).max(0))[:int(os.environ['TOP'])]; Y = Y[top]
cells = []
for y in Y:
    D_ = y[None] - P; A = np.vstack([y[None], D_]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D_ * D_, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(400 * NPS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:NPS]
    cells.append(U)
allp = np.vstack(cells); ix = np.repeat(np.arange(len(cells)), [len(c) for c in cells])
grid = np.arange(0, 360, STEP); blocked = np.zeros((3, len(Y), len(grid)), bool)
for k0 in range(3):
    for t, phi in enumerate(grid):
        V = frame23(k0, phi); caps = caps_for(V, k0); pn = make_pn(V)
        sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1)
        for k, (cc, rho) in enumerate(caps):
            sl[:, k] = np.maximum(sl[:, k], rho - np.degrees(np.arccos(np.clip(allp @ PH[cc], -1, 1))))
        cs = np.full((len(cells), 5), np.inf); np.minimum.at(cs, ix, sl); blocked[k0, :, t] = cs.max(1) <= 0
frac = blocked.mean(2)                     # (3, NU)
print(f'{len(Y)} lens units (|y| >= 0.55), {NPS} sampled partners each, φ step {STEP}°', flush=True)
for k0 in range(3):
    f = frac[k0]; print(f'  k0 = {k0+1}: units blocking some φ {np.mean(f > 0):.3f}; max blocked fraction {f.max():.3f}; mean {f.mean():.4f}', flush=True)
best_any = frac.min(0)                     # a unit blocks at least this fraction on every circle
print(f'  max over units of min over k0 of blocked fraction: {best_any.max():.3f}', flush=True)
if not os.environ.get('TOP'): np.save('Borsuk/agents/open3b/out/f23_lens_blocked.npy', blocked)
