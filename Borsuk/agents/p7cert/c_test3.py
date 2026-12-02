import json, os, subprocess, sys, random
leaves = [json.loads(l) for l in open(sys.argv[1]) if '"cert"' in l]
random.seed(1); pick = random.sample(leaves, min(int(sys.argv[2]), len(leaves)))
inp = '%s %r %d %d %d\n' % (sys.argv[3], 1.0 / 512, 400000, 0, len(pick)) + '\n'.join(' '.join(repr(v) for v in l['lo'] + l['hi']) for l in pick) + '\n'
env = dict(os.environ, P7TEST=sys.argv[4])
out = subprocess.run(['Borsuk/agents/p7cert/bin_mac/p7cert'], input=inp, capture_output=True, text=True, env=env).stdout
print('\n'.join(l for l in out.split('\n') if 'test' in l or l.startswith('box'))[-3000:])
