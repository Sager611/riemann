import json, numpy as np, sys
d = json.load(open(sys.argv[1])); th = np.array(d['theta']); print(d['best']); print(np.round(th, 4)); np.save(sys.argv[2], th)
