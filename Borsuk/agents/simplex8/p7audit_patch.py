#!/usr/bin/env python3
"""simplex8 audit: make a patched copy of p7cert.c (rounding gaps closed) in Borsuk/agents/simplex8/p7audit/.
Fix 1 (lip block): mk(Td*EK*Td) (round-to-nearest product wrapped as exact) -> mul(mk(Td*EK), mk(Td)) (outward).
Fix 2 (V candidate): Thmin = Th0.lo - dTh (round-to-nearest) -> nextafter(Th0.lo - dTh, -INFINITY)."""
import os, hashlib
src = open('Borsuk/agents/p7cert/p7cert.c').read()
print('source sha256', hashlib.sha256(src.encode()).hexdigest()[:16])
old1 = "u = add(u, mk(Td[j][i] * EK[k][j][l] * Td[l][m]));"
new1 = "u = add(u, mul(mk(Td[j][i] * EK[k][j][l]), mk(Td[l][m])));"
old2 = "double Thmin = Th0.lo - dTh;"
new2 = "double Thmin = nextafter(Th0.lo - dTh, -INFINITY);"
assert src.count(old1) == 1 and src.count(old2) == 1
out = src.replace(old1, new1).replace(old2, new2)
os.makedirs('Borsuk/agents/simplex8/p7audit', exist_ok=True)
open('Borsuk/agents/simplex8/p7audit/p7cert_fixed.c', 'w').write(out)
open('Borsuk/agents/simplex8/p7audit/p7cert_orig.c', 'w').write(src)
print('written p7cert_fixed.c and p7cert_orig.c')
