"""pgamma.py — capture probability p(g): two directions at angle g lie in one closed cell of a Haar-random central regular simplex
fan in R^4 (agent low5; NUMERICAL, binomial standard errors). Usage: pgamma.py N g1,g2,..."""
import sys, json, numpy as np
N = int(sys.argv[1]); gs = [float(x) for x in sys.argv[2].split(',')]; rng = np.random.default_rng(5)
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
out = {}
for g in gs:
    hits = 0; done = 0
    while done < N:
        m = min(200000, N - done)
        u = rng.normal(size=(m, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
        w = rng.normal(size=(m, 4)); w -= (w * u).sum(1, keepdims=True) * u; w /= np.linalg.norm(w, axis=1, keepdims=True)
        v = np.cos(np.radians(g)) * u + np.sin(np.radians(g)) * w     # random pair at angle g = random rotation of a fixed pair
        cu = np.argmax(u @ V5.T, 1); cv = np.argmax(v @ V5.T, 1); hits += int((cu == cv).sum()); done += m
    p = hits / N; out[g] = (round(p, 6), round(float(np.sqrt(p * (1 - p) / N)), 6))
print(json.dumps(out))
