"""open3/tri2_exact.py - interval-exact TRI2 test (agent open3): for each ordered contact pair (P, Q) and jq in {1,2,3},
the set of rotations alpha blocked by cross edges is a union of half-open arcs; TRI2 fails iff all 18 unions cover the circle.
Reports, per (P, Q, jq), the coverage margin eps* = max eps such that the arcs shrunk by eps on both ends still cover
(eps* < 0: a free rotation exists, |eps*| = its half-width)."""
import numpy as np
def arcs_for(phy, phz, jq):
    # alpha in (phy-90, phy] and alpha in (phz-90*jq-90, phz-90*jq]  (mod 360); returns (lo, hi] list
    a = ((phy - 90) % 360, 90.0); b = ((phz - 90 * jq - 90) % 360, 90.0)
    # intersect two arcs of length 90 given by start (open) and length
    out = []
    for sh in (-360, 0, 360):
        lo = max(a[0], b[0] + sh); hi = min(a[0] + a[1], b[0] + sh + b[1])
        if hi > lo + 1e-15: out.append((lo % 360, hi - lo))
    return out
def coverage_margin(arcs):
    # arcs: list of (start, length) half-open (start, start+length]; returns max eps s.t. shrunk arcs cover circle
    if not arcs: return -180.0
    def covers(eps):
        iv = [((s + eps) % 360, l - 2 * eps) for s, l in arcs if l > 2 * eps]
        if not iv: return False
        # unwrap: find a point covered, sweep
        ev = []
        for s, l in iv:
            e = s + l
            if e <= 360: ev.append((s, e))
            else: ev.append((s, 360.0)); ev.append((0.0, e - 360))
        ev.sort(); cur = 0.0
        for s, e in ev:
            if s > cur + 1e-13: return False
            cur = max(cur, e)
        return cur >= 360 - 1e-13
    lo, hi = -90.0, 90.0
    if not covers(lo): return -999
    for _ in range(60):
        mid = (lo + hi) / 2
        if covers(mid): lo = mid
        else: hi = mid
    return lo
def tri2_report(X, tol=1e-9):
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < tol; np.fill_diagonal(A, False)
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); ph = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    res = {}
    for P in range(3):
        for Q in range(3):
            if P == Q: continue
            NP_ = [y for y in np.flatnonzero(A[P]) if y > 2 and nb[y] > 1e-12]
            NQ_ = [z for z in np.flatnonzero(A[Q]) if z > 2 and nb[z] > 1e-12]
            E = [(y, z) for y in NP_ for z in NQ_ if A[y, z]]
            for jq in (1, 2, 3):
                arcs = [a for (y, z) in E for a in arcs_for(ph[y], ph[z], jq)]
                res[(P, Q, jq)] = (len(E), coverage_margin(arcs))
    return res
if __name__ == '__main__':
    import sys
    X = np.load(sys.argv[1])
    r = tri2_report(X)
    for k, v in sorted(r.items()): print(k, 'cross edges', v[0], 'margin', round(v[1], 6))
    print('TRI2 FAILS (all covered):', all(v[1] >= 0 for v in r.values()))
