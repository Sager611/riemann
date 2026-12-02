import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from covlib import sorted_boxes
for nb in (5, 6, 7):
    B = sorted_boxes(2.0 ** -nb); A = np.array([np.r_[lo, hi] for lo, hi in B]); np.save('Borsuk/agents/dr5/out/boxes_w%d.npy' % nb, A); print(nb, len(A))

