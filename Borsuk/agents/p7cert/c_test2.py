import os, subprocess, time, sys
r0 = 0.3914; dmax = (2 - 5 * r0) / (3 * r0 - 1)
boxes = []
for hw in [float(x) for x in sys.argv[1].split(',')]:
    s = [0.0] * 10; s[4] = dmax
    lo = [max(v - hw, 0.0) for v in s]; hi = [v + hw for v in s]
    boxes.append((lo, hi))
inp = '%r %r %d %d %d\n' % (r0, 1.0 / 512, 400000, 2, len(boxes)) + '\n'.join(' '.join(repr(v) for v in lo + hi) for lo, hi in boxes) + '\n'
t0 = time.time()
out = subprocess.run([os.environ.get('P7CERT_BIN', 'Borsuk/agents/p7cert/bin_mac/p7cert')], input=inp, capture_output=True, text=True).stdout
print(out); print('time %.2f' % (time.time() - t0))
