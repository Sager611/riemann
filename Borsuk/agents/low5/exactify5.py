"""exactify5.py — exact admissible five-contact set from a float set (agent low5). Contacts: rational points exactly on |p|^2 = R
(powcert5.py's construction: R = k/DEN^2, a four-squares point N on the sphere, second intersection of the line N -> target);
other points: scaled by sc*(1 - kappa) toward o (sc = sqrt(R/r0)), rounded to Z/2^28. Writes {R, contacts, SCALE, points}; check with
exactverify5.py. Usage: exactify5.py CONF.json X.npy OUT.json [DEN=4096] [kappa=auto]   (X: contacts first, as in the CEGAR outputs)"""
import numpy as np, sys, json, math
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); X = np.load(sys.argv[2])[:, :4]; OUT = sys.argv[3]
DEN = int(sys.argv[4]) if len(sys.argv) > 4 else 4096
P0 = np.array(J['P'], float); r0 = float(J['r']); assert np.allclose(X[:5], P0, atol=1e-9), 'contacts must come first'
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
k = int(round(r0 * DEN * DEN)); R = Fr(k, DEN * DEN); Nq = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r0)
def rat(v, den=10 ** 12): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, centre, target):
    w_ = rat(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum((base[i] - centre[i]) * w_[i] for i in range(4)); t = -2 * nw / ww
    return [base[i] + t * w_[i] for i in range(4)]
Pq = [second_point(Nq, [Fr(0)] * 4, sc * P0[a]) for a in range(5)]
assert all(sum(t * t for t in p) == R for p in Pq)
err = max(np.abs(np.array([[float(t) for t in p] for p in Pq]) - sc * P0).max(), 1e-15)
kappa = float(sys.argv[5]) if len(sys.argv) > 5 else 3 * abs(sc - 1) + 10 * err + 3e-8
S = 2 ** 28; Y = X[5:] * sc * (1 - kappa); Yi = np.round(Y * S).astype(np.int64)
json.dump({'R': str(R), 'contacts': [[str(t) for t in p] for p in Pq], 'SCALE': S, 'points': Yi.tolist(), 'kappa': kappa, 'src': [sys.argv[1], sys.argv[2]]}, open(OUT, 'w'))
print(json.dumps({'R': str(R), 'r0': r0, 'sc_minus_1': sc - 1, 'contact_err': err, 'kappa': kappa, 'n_points': len(Yi)}))
