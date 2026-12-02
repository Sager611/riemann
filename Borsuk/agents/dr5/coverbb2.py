"""coverbb2: per-box facet maxima of the R' relaxation on one s_01-slice (agent dr5; float LP; certificates checked separately).
Box = sorted lambda box.  Relaxation: slicelib.Slice rows (identities with McCormick on z = lam_b s_ab, sorted lam, sum lam = 1,
lam in [183/2000, 1/4], r in [3/8, 0.3795], sum s >= D0P7, slice T0 <= s_01 <= T1, pair bounds) + PSD cuts + eta cuts.
Cut warm-up (lazy cuts on NWARM directions), then OBBT on (s, r, lam) with cuts on, then facet LPs with cuts on (lazy).
Usage: coverbb2.py T0 T1 BOXES.npy I0 I1 DIRS.npy OUT.jsonl     (BOXES.npy rows = lo(5), hi(5))"""
import sys, time, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import slicelib
from slicelib import *
from covlib import face_qp, eta_rows_fast
slicelib.eta_rows = eta_rows_fast
T0, T1 = float(sys.argv[1]), float(sys.argv[2]); BX = np.load(sys.argv[3]); I0, I1 = int(sys.argv[4]), int(sys.argv[5])
DIRS = np.load(sys.argv[6]); OUT = sys.argv[7]
rng = np.random.default_rng(I0)
with open(OUT, 'a') as f:
    for bi in range(I0, min(I1, len(BX))):
        t0 = time.time(); lo, hi = BX[bi, :5], BX[bi, 5:]
        sl = np.zeros(10); sh = np.full(10, 0.92); sl[0] = T0; sh[0] = T1
        S = Slice(sl, sh); S.lo[11:16] = np.maximum(S.lo[11:16], lo); S.hi[11:16] = np.minimum(S.hi[11:16], hi)
        S.pairbound(); feas = True
        for t in range(6):
            c = np.zeros(NV); c[:10] = rng.normal(size=10); v, _ = S.lpmax(c, maxit=15)
            if v is None: feas = False; break
        if feas: feas = S.obbt(rounds=1, idx=list(range(16)))
        if not feas:
            f.write(json.dumps({'i': bi, 'ok': False, 't': round(time.time() - t0, 2)}) + '\n'); f.flush(); continue
        vals = []
        for c10 in DIRS:
            c = np.zeros(NV); c[:10] = c10; v, _ = S.lpmax(c, maxit=15); vals.append(round(v, 6) if v is not None else None)
        f.write(json.dumps({'i': bi, 'ok': True, 'vals': vals, 'slo': np.round(S.lo[:16], 6).tolist(), 'shi': np.round(S.hi[:16], 6).tolist(),
                            'ncuts': len(S.cuts), 't': round(time.time() - t0, 2)}) + '\n'); f.flush()

