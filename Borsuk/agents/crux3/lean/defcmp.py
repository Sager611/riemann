import re, sys
A = open('Borsuk/agents/lean6/Route6.lean').read(); B = open('Borsuk/agents/crux3/lean/FiniteMargin.lean').read()
def block(src, name):
    m = re.search(r'^(abbrev|def) ' + re.escape(name) + r'\b.*?(?=\n\s*\n|\n/--|\ntheorem|\ndef |\nabbrev |\nend )', src, re.S | re.M)
    return ' '.join(m.group(0).split()) if m else None
for n in ['E', 'Splits', 'IsMinBall', 'ContactRep', 'Open3', 'Open4', 'Open5']:
    a, b = block(A, n), block(B, n)
    print(n, 'IDENTICAL' if a and a == b else 'DIFFER', '' if a == b else (a, b))
