import json, sys
from collections import Counter
for fn in sys.argv[1:]:
    R = [json.loads(l) for l in open(fn)]
    c = Counter(); mins = Counter()
    for r in R:
        common = set(range(5))
        for f in r['F']: common &= set(f)
        c[len(common)] += 1
        mins[min(len(f) for f in r['F'])] += 1
    print(fn, len(R), 'common far-core size:', dict(sorted(c.items())), '| min |F| over vertices:', dict(sorted(mins.items())))

