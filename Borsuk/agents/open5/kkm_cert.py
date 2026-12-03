"""kkm_cert.py — exact certificate builder for a KKM blocking set (agent open5).
Input: a low5 PowAll cert (exact rational contacts, R) and a numerical solution of kkm_block.py (frame 'pow', 10 points X, offsets b).
Output: JSON with exact rationals: R, contacts p_0..p_4, points x_0..x_4 (= X[0..4]), y_0..y_4 (= X[5..9]), offsets b, threshold T2 (= min_s
|x_s - y_s|^2, a rational). The certificate claims (checked exactly by kkm_verify.py):
  (A) admissible: |p_a|^2 = R, 0 = sum lam_a p_a with all lam_a > 0, |p_a - p_b|^2 <= 1; every point has |x|^2 < R, |x - p_a|^2 <= 1 for all a;
      all pairwise squared distances among the 15 points <= 1;
  (B) strict cells: <x_s, p_s - p_t> + b_s - b_t > 0 and the same for y_s, for all s and t != s;
  (C) |x_s - y_s|^2 >= T2 for all s.
By Theorem KKM (KKM.md) every power diagram of the contacts (weights W = 2b, any b, any tie-breaking) then has a part containing some pair
(x_s, y_s), i.e. two points at distance >= sqrt(T2).
Usage: kkm_cert.py LOW5CERT.json SOL.json OUT.json [DENOM_EXP] [SHRINK_EXP]"""
import sys, json
from fractions import Fraction as Fr

def main():
    C = json.load(open(sys.argv[1])); S = json.load(open(sys.argv[2])); out = sys.argv[3]
    e = int(sys.argv[4]) if len(sys.argv) > 4 else 32; k = int(sys.argv[5]) if len(sys.argv) > 5 else 24
    assert S['frame'] == 'pow', 'only the power-diagram frame is certified here'
    R = Fr(C['R']); P = [[Fr(t) for t in p] for p in C['contacts']]
    den = 2 ** e; sh = 1 - Fr(1, 2 ** k)
    X = [[Fr(round(v * den), den) * sh for v in x] for x in S['X']]
    b = [Fr(round(v * den), den) * sh for v in S['b']]
    pts = [x for x in X]
    T2 = min(sum((pts[s][i] - pts[s + 5][i]) ** 2 for i in range(4)) for s in range(5))
    json.dump({'R': str(R), 'contacts': [[str(t) for t in p] for p in P], 'x': [[str(t) for t in x] for x in X[:5]],
               'y': [[str(t) for t in x] for x in X[5:]], 'b': [str(t) for t in b], 'T2': str(T2), 'src': [sys.argv[1], sys.argv[2]],
               'tau_float': S['tau'], 'gamma_float': S['gamma']}, open(out, 'w'), indent=0)
    print(out, 'T =', float(T2) ** 0.5)

if __name__ == '__main__':
    main()
