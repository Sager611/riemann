import json, itertools
json.dump({'n': 6, 'edges': [list(e) for e in itertools.combinations(range(6), 2)]}, open('tests/k6.json', 'w'))
E = [list(e) for e in itertools.combinations(range(5), 2)] + [[5, i] for i in range(4)]
json.dump({'n': 6, 'edges': E}, open('tests/k6minus.json', 'w'))
