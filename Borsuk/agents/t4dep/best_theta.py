import json, sys, numpy as np
R = [json.loads(l) for l in open(sys.argv[1])]; b = min(R, key=lambda d: d['val']); print(b['val'], b['kind'], b['K'])
np.save(sys.argv[2], np.c_[np.array(b['theta']), b['col']])
