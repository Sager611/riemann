import sys
lines = open(sys.argv[1]).read().splitlines()
toks = ' '.join(lines[1:]).split()
def span(toks, i):
    if toks[i] == 'N':
        i = span(toks, i + 2)
        return span(toks, i)
    return i + 17
e = span(toks, 0)
open(sys.argv[2], 'w').write(lines[0] + '\n' + ' '.join(toks[:e]) + '\n')
print('facet0 tokens', e)
