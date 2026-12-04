import sys, json, os
import numpy as np
os.environ['SB_R'] = '0.368'
sys.argv = ['x', '15', 'dbg', '99', '100', '0']
src = open('sdpbar.py').read().split('import os\nRFIX')[0]
exec(src)
lam0 = np.array([0.2092, 0.1067, 0.1561, 0.264, 0.264]); lam0 /= lam0.sum()
for mu in (0, 1e-6, 2e-5):
    print(mu, sdp(lam0, 0.368, mu)[0])
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
print('sdp_bound', sdp_max_t(rec, 0.99, lam0, np.zeros(5), 0.368, 0.368)[1])

