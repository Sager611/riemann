"""qbuild: exact (dyadic) slice polytope Q_j from a cover aggregate (agent dr5).  Rows over y = (s(10), r):
integer facet directions (e_k; e_0 + e_k; e_k - e_0; e_k + e_l (1 <= k < l); all-ones) with dyadic upper bounds beta (rounded up, +1e-5),
sum s >= D (as -sum s <= -D), bounds: s_01 in [T0, T1], 0 <= s_k <= 0.92 (k >= 1)... (dyadic), r in [3/8, rho] (rho dyadic, rounded up)."""
import numpy as np, os, math
from fractions import Fraction as Fr
BAND = os.environ.get('DR5_BAND', 'A')
RLO_EXACT = {'A': Fr(3, 8), 'B': Fr(50351, 135868) + Fr(1, 256), 'C': Fr(3727, 10000), 'D1': Fr(3715, 10000)}[BAND]
def rlo_dyadic(): return float(np.floor(float(RLO_EXACT) * 2**30) / 2**30) if BAND != 'A' else 0.375
D_NUM, D_EXP = int(os.environ.get('DR5_DNUM', '813717991676')), 40    # DR5_DNUM=813717991675: D'' <= 205/277 (lean4's P7Pow_3795 constant)
def int_dirs():
    E = np.eye(10, dtype=np.int64); C = [E[k] for k in range(10)]; nrm = [1.0] * 10
    for k in range(1, 10): C.append(E[0] + E[k]); nrm.append(np.sqrt(2)); C.append(E[k] - E[0]); nrm.append(np.sqrt(2))
    for k in range(1, 10):
        for l in range(k + 1, 10): C.append(E[k] + E[l]); nrm.append(np.sqrt(2))
    C.append(np.ones(10, dtype=np.int64)); nrm.append(np.sqrt(10))
    return np.array(C), np.array(nrm)
def up(x, e=24): return np.ceil(np.asarray(x) * 2**e) / 2**e
def build(T0, T1, agg, margin=1e-5):
    """returns dict with A (float, exact small ints), b (dyadic floats), bounds (dyadic floats); same order as dirs3.npy."""
    C, nrm = int_dirs(); beta_n = np.asarray(agg['beta'])
    assert len(beta_n) == len(C), (len(beta_n), len(C))
    b = up(beta_n * nrm + margin)
    A = [np.r_[C[i].astype(float), 0.0] for i in range(len(C))]; bb = list(b)
    A.append(np.r_[-np.ones(10), 0.0]); bb.append(-D_NUM / 2.0**D_EXP)
    rho = float(up(float(agg['rmax']) + 1e-6))
    # slice bounds: dyadic (2^-30) outer bounds of the EXACT decimal slice [T0, T1] used by the cover lemma (cover_check2/3: Fr(T0s)),
    # and of 23/25 (s_k <= 0.92): every configuration of the decimal slice lies in the bounds box (v2, 2026-12-02 16:40 UTC)
    t0, t1 = Fr(str(T0)), Fr(str(T1))
    lo0 = math.floor(t0 * 2**30) / 2**30; hi0 = math.ceil(t1 * 2**30) / 2**30; sm = math.ceil(Fr(23, 25) * 2**30) / 2**30
    bounds = [(lo0, hi0)] + [(0.0, sm)] * 9 + [(rlo_dyadic(), rho)]
    return {'A': np.array(A), 'b': np.array(bb), 'bounds': bounds, 'slice': (float(T0), float(T1))}






