import sys
a = open(sys.argv[1]).read().split()
b = open(sys.argv[2]).read().split()
print('identical' if a == b else 'differ', len(a), len(b))
sa = [x for x in a if x in ('N', 'L')]
sb = [x for x in b if x in ('N', 'L')]
print('same N/L shape' if sa == sb else 'shape differs')
