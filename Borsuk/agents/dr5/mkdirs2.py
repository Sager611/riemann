import numpy as np
D = []
for k in range(10): D.append(np.eye(10)[k]); D.append(-np.eye(10)[k])
for k in range(10):
    for l in range(k + 1, 10):
        D.append((np.eye(10)[k] + np.eye(10)[l]) / np.sqrt(2)); D.append((np.eye(10)[k] - np.eye(10)[l]) / np.sqrt(2)); D.append((np.eye(10)[l] - np.eye(10)[k]) / np.sqrt(2))
D.append(np.ones(10) / np.sqrt(10))
np.save('Borsuk/agents/dr5/out/dirs2.npy', np.array(D)); print(len(D))

