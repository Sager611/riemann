import sys, os, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/ple3'); import plelib
os.makedirs('Borsuk/agents/ple3/data', exist_ok=True)
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); r = float((Z[:3] ** 2).sum(1).max())
    P = Z[:3, :2]; ang = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360
    A = (ang[1] - ang[0]) % 360; B = (ang[2] - ang[1]) % 360
    name = os.path.basename(f).replace('.json', '').replace('.npy', '')
    np.save(f'Borsuk/agents/ple3/data/{name}.npy', Z)
    print(name, 'r', round(r, 6), 'angles', round(ang[0], 3), 'A', round(A, 4), 'B', round(B, 4), 'n', len(Z))
