"""sym_fan.py - SYMMETRIC central fans (open3b): simplex frame whose 3-cycle (v0 v1 v2) is the contact rotation (120 deg in W, identity on
Pi):  v_i = (sqrt(5/6) a_i, c), a_i = (cos(alpha + 90 + 120 i), sin(...)), c = (cos b, sin b)/sqrt(6) in Pi;  v3, v4 in Pi with v3 + v4 = -3c.
2-parameter family (alpha, beta); alpha = 0 puts a_i on the contacts (contact cells never reach their stars).  For each set: best
max-cell-diameter over a grid, and the fraction of grid fans good at T = 0.97 / 0.99 / 0.999 (no closed cell with a pair >= T).
Usage: sym_fan.py NA NB files...   (NA alpha steps over [0,120), NB beta steps over [0,360))"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
def frame(al, be):
    th = np.deg2rad(90 + al + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V = np.zeros((5, 4)); V[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(th), np.sin(th)]; V[:3, 2:] = c
    V[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V
_G = frame(0, 0); assert np.allclose(_G @ _G.T, np.eye(5) * 1.25 - 0.25)
def main():
    NA, NB = int(sys.argv[1]), int(sys.argv[2])
    grid = [(a, b) for a in np.arange(NA) * 120 / NA for b in np.deg2rad(np.arange(NB) * 360 / NB)]
    for f in sys.argv[3:]:
        X = np.load(f)[:, :4]; D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= 0.8 ** 2, 1)); d = np.sqrt(np.maximum(D2[I, J], 0))
        best = (9, None); good = {0.97: 0, 0.99: 0, 0.999: 0}
        for a, b in grid:
            S = X @ frame(a, b).T; M = S.max(1, keepdims=True); C = S >= M - 1e-9        # closed cells
            same = np.any(C[I] & C[J], 1); m = d[same].max() if same.any() else 0.0
            if m < best[0]: best = (m, (a, np.rad2deg(b)))
            for T in good: good[T] += m < T
        print(f"{f.split('/')[-1]:34s} n {len(X):4d}  best sym fan {best[0]:.4f} at (alpha, beta) = ({best[1][0]:.1f}, {best[1][1]:.1f}); good fraction T 0.97 {good[0.97]/len(grid):.3f}  0.99 {good[0.99]/len(grid):.3f}  0.999 {good[0.999]/len(grid):.3f}", flush=True)
if __name__ == '__main__':
    main()
