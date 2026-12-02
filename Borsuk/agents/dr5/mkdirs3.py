import numpy as np
E = np.eye(10); D = [E[k] for k in range(10)]
for k in range(1, 10): D.append((E[0] + E[k]) / np.sqrt(2)); D.append((E[k] - E[0]) / np.sqrt(2))
for k in range(1, 10):
    for l in range(k + 1, 10): D.append((E[k] + E[l]) / np.sqrt(2))
D.append(np.ones(10) / np.sqrt(10))
np.save('Borsuk/agents/dr5/out/dirs3.npy', np.array(D)); print(len(D))

