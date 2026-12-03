"""petersen_adm.py (agent t4dep): admission of SEP-1 / SEP-1c on low5's Petersen 15-point set K_c (contacts p_a = c (e_a - 1/5),
points z_jk = -(1/2)(e_j + e_k - 2/5) in H = {sum = 0} of Q^5; r = 4c^2/5, valid for r in (3/10, 0.32033]) at several c and T."""
import sys, os, itertools, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from blockers import BH
from sep import analyse
for cnum in (0.6125, 0.62, 0.625, 0.63):      # r = 4c^2/5 = 0.3001 .. 0.3175
    e = np.eye(5); P = cnum * (e - 0.2); Z = np.array([-0.5 * (e[j] + e[k] - 0.4) for j, k in itertools.combinations(range(5), 2)])
    X = np.vstack([P, Z]) @ BH; r = 0.8 * cnum ** 2
    for T in (1.0 - 1e-9, 0.99, 0.97, 0.95):
        for merge in ('0', '0.5'):
            os.environ['SC_MERGE'] = merge; rec = analyse('petersen_c%.4f' % cnum, X, T)
            print(json.dumps({'set': rec['name'], 'r': round(r, 5), 'T': round(T, 4), 'merge': merge, 'far_edges': rec['far_edges'],
                              'lists': rec['list_hist'], 'ok': rec['SEP1_ok']}))
