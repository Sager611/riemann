import sys, json, math
sys.path.insert(0, 'Borsuk/code')
from fractions import Fraction as Fr
from omegaq import omega_Q
import rlib
u = json.loads(sys.argv[1]); side = float(sys.argv[2]); out = sys.argv[3]
lo = [x for x in u]; hi = [min(1.0, x + side) for x in u]
balls, (rm, rp) = omega_Q(lo, hi)
R = rlib.sqrt_up(Fr(rp))
root = {'balls': [[list(c), r2] for c, r2 in balls], 'halves': [[[0, 0, 0, 1.0], 0.5]], 'R': R, 'init': [[[0, 0, 0, 1.0], rlib.fdn(1 - Fr(R)), 0.5]], 'u': [lo, hi], 'rho': [rm, rp]}
json.dump(root, open(out, 'w')); print(json.dumps({'R': R, 'rho': [rm, rp], 'r2': [b[1] for b in balls]}))
