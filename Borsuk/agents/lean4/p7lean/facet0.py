import sys
lines = open(sys.argv[1]).read().splitlines()
toks = ' '.join(lines[1:]).split()
LEAF = 18 if lines[0].startswith('P7POWCERT') else 16


def span(toks, i):
    if toks[i] == 'N':
        i = span(toks, i + 2)
        return span(toks, i)
    return i + 1 + LEAF
e = span(toks, 0)
open(sys.argv[2], 'w').write(lines[0] + '\n' + ' '.join(toks[:e]) + '\n')
print('facet0 tokens', e)
