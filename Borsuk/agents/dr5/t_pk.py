import pickle, sys
d = pickle.load(open(sys.argv[1], 'rb'))
print(sorted(d.keys())); print({k: (type(v).__name__, len(v) if hasattr(v, '__len__') else v) for k, v in d.items() if k != 'info'}); print(d['info'])
print(sorted(d['Q'].keys()))
