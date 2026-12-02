#!/usr/bin/env python3
"""mk_anchor.py (agent crux3): anchored sub-bodies of crux4 for the one-anchor X-dependent rule (topmost point a of X):
Omega_a = Omega4 cap B(a, 1) cap {x4 <= a4}.  Every pair x, y in Omega_a with |x - y| <= 1 lies in the admissible set
{q_1..q_4, a, x, y} whose topmost point is a (ties: a), so an anchored fixed rule exists at a  <=>  Omega_a is band-colourable."""
import json, numpy as np
base = json.load(open('Borsuk/agents/crux3/out/inst4_reg_third.json')); R = np.sqrt(1 / 3)
qh = np.array([1, 1, 1]) / np.sqrt(3)
def anchor(y, z):
    a = np.r_[y, z]; assert a @ a <= 1 / 3 + 1e-12 and all(np.sum((np.array(c) - a) ** 2) <= 1 + 1e-12 for c in base['centers']) and z <= 0.5
    return a
A = {'A1_topcentre': anchor(np.zeros(3), 0.5), 'A2_top_to_q1': anchor(np.sqrt(1 / 12) * qh, 0.5),
     'A3_top_to_face1': anchor(-np.sqrt(1 / 12) * qh, 0.5), 'A4_top_to_edge': anchor(np.sqrt(1 / 12) * np.array([1.0, 0, 0]), 0.5),
     'A5_sphere_z03_to_q1': anchor(np.sqrt(1 / 3 - 0.09) * qh * (1 - 1e-9), 0.3), 'A6_lowerhalf': None}
for k, a in A.items():
    J = dict(base); J['centers'] = list(base['centers']); J['cuts'] = list(base['cuts'])
    if a is None: J['cuts'] = J['cuts'] + [[0, 0, 0, 1, 0.0]]; J['note'] = 'crux4 lower half (anchor = contact, X below the contact hyperplane)'
    else:
        J['centers'] = J['centers'] + [a.tolist()]; J['cuts'] = J['cuts'] + [[0, 0, 0, 1, float(a[3])]]; J['note'] = 'crux4 anchored at %s' % a.round(4).tolist()
    json.dump(J, open('Borsuk/agents/crux3/out/inst4_%s.json' % k, 'w')); print(k, J['note'])
