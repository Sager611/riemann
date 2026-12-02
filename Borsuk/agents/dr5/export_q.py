"""Export the exact slice polytopes Q_j and rules of a band to JSON (committed; the .npz aggregates are gitignored) (agent dr5).
Usage: export_q.py BAND OUT.json    (BAND A: agg_*.npz + rules_v1.json; B/C: agg{B,C}_*.npz + rules_{B,C}.json)"""
import sys, json, os, numpy as np
BAND = sys.argv[1]; os.environ['DR5_BAND'] = BAND
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
pre = 'agg' if BAND == 'A' else 'agg' + BAND
rules = json.load(open('Borsuk/agents/dr5/' + ('rules_v1.json' if BAND == 'A' else 'rules_%s.json' % BAND)))
C, _ = qbuild.int_dirs(); out = {'band': BAND, 'D': [qbuild.D_NUM, qbuild.D_EXP], 'r_lo': str(qbuild.RLO_EXACT), 'dirs': C.tolist(), 'slices': []}
for sl in SL:
    a, b = sl.split(); G = np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (pre, a, b)); QD = qbuild.build(a, b, G)
    beta = QD['b'][:len(C)]; assert np.all(beta * 2**24 == np.round(beta * 2**24))
    rho = QD['bounds'][10][1]; assert rho * 2**24 == round(rho * 2**24)
    out['slices'].append({'T0': a, 'T1': b, 'beta_x2^24': [int(round(v * 2**24)) for v in beta], 'rho_x2^24': int(round(rho * 2**24)),
                          'r_lo_dyadic_x2^30': int(round(QD['bounds'][10][0] * 2**30)), 'rule_BH_BL_GL_KAP_K0': rules.get(sl)})
json.dump(out, open(sys.argv[2], 'w'), indent=0); print('wrote', sys.argv[2], len(out['slices']), 'slices')

