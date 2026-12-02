import sys, collections
f = sys.argv[1]; cnt = collections.Counter(); byt = collections.Counter()
for line in open(f):
    t = line.split(None, 1)[0] if line.strip() else ''
    cnt[t] += 1; byt[t] += len(line)
tot = sum(byt.values())
print(f, tot)
for t, b in byt.most_common(8): print('%-3s lines %8d  bytes %10d  %.1f%%' % (t, cnt[t], b, 100 * b / tot))
