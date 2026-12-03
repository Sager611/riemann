import json, sys
C = json.load(open(sys.argv[1])); k = int(sys.argv[2]); out = sys.argv[3]
d = {'svs': C['cones'][k]['verts']}
if len(sys.argv) > 4: d['init'] = sys.argv[4]
json.dump(d, open(out, 'w')); print(C['cones'][k]['perm'], C['cones'][k]['F4'])
