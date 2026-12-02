import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from covlib import sorted_boxes
from slicelib import LMIN
B = sorted_boxes(2.0 ** -7); A = np.array([np.r_[lo, hi] for lo, hi in B]); np.save('Borsuk/agents/dr5/out/boxes_w7_B.npy', A); print('LMIN', LMIN, len(A))

