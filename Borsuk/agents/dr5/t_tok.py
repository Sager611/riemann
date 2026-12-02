import sys
t = open(sys.argv[1]).read().split(); i = int(sys.argv[2])
print(' '.join(t[max(0, i - 120):i + 30]))
