import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
exec(open('Borsuk/agents/open3b/t_crown.py').read().split('for eps, s in')[0])
np.save('Borsuk/agents/open3b/out/crown15.npy', build(0.1, 0.25))
