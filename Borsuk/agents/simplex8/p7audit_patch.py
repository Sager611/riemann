#!/usr/bin/env python3
"""simplex8 audit: make a patched copy of p7cert.c (rounding gaps closed) in Borsuk/agents/simplex8/p7audit/.
Fix 1 (lip block): mk(Td*EK*Td) (round-to-nearest product wrapped as exact) -> mul(mk(Td*EK), mk(Td)) (outward).
Fix 2 (V candidate): Thmin = Th0.lo - dTh (round-to-nearest) -> nextafter(Th0.lo - dTh, -INFINITY).
Fix 3 (setup_box, fail-closed guard): the products EK*T (EK in {0, +-1/2, +-1}) wrapped as exact are exact only if no
T entry is tiny (subnormal results); reject the box if some nonzero |T_ij| < 2^-1000."""
import os, hashlib
src = open('Borsuk/agents/p7cert/p7cert.c').read()
print('source sha256', hashlib.sha256(src.encode()).hexdigest()[:16])
old1 = "u = add(u, mk(Td[j][i] * EK[k][j][l] * Td[l][m]));"
new1 = "u = add(u, mul(mk(Td[j][i] * EK[k][j][l]), mk(Td[l][m])));"
old2 = "double Thmin = Th0.lo - dTh;"
new2 = "double Thmin = nextafter(Th0.lo - dTh, -INFINITY);"
old3 = "if (!(nextafter(sqrt(nr), INFINITY) < 0.5)) return 0; }"
new3 = old3 + "\n  for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) if (B->T[i][j] != 0 && fabs(B->T[i][j]) < 0x1p-1000) return 0;   // audit fix 3"
assert src.count(old1) == 1 and src.count(old2) == 1 and src.count(old3) == 1
out = src.replace(old1, new1).replace(old2, new2).replace(old3, new3)
os.makedirs('Borsuk/agents/simplex8/p7audit', exist_ok=True)
open('Borsuk/agents/simplex8/p7audit/p7cert_fixed.c', 'w').write(out)
open('Borsuk/agents/simplex8/p7audit/p7cert_orig.c', 'w').write(src)
print('written p7cert_fixed.c and p7cert_orig.c')
