import json, itertools
P = list(itertools.combinations(range(5), 2))
E = [[i, j] for i in range(10) for j in range(i + 1, 10) if not set(P[i]) & set(P[j])]
rec = {'k': 10, 'edges': E, 'F': [list(p) for p in P]}
open('enum/petersen_sys.jsonl', 'w').write(json.dumps(rec) + chr(10))

