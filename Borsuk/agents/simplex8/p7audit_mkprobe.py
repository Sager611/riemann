#!/usr/bin/env python3
"""simplex8 audit: build p7probe.c = copy of p7cert.c that also dumps a random subsample of ACCEPTED direction patches
(box index, facet axis, centre v, half-width s, certified bound b) to the file named by env P7DUMP (rate env P7RATE).
The certifier logic is untouched; only an fprintf is added in the acceptance branch."""
src = open('Borsuk/agents/simplex8/p7audit/p7cert_fixed.c').read()
old = "if (b < -1e-12) { if (TESTK) test_patch(&B, &P, b);"
assert src.count(old) == 1
new = ("if (b < -1e-12) { if (DUMPF && urand() < DUMPRATE) fprintf(DUMPF, \"%d %d %.17g %.17g %.17g %.17g %.17g %.17g\\n\", bi, P.ax, P.v[0], P.v[1], P.v[2], P.v[3], P.s, b); "
       "if (TESTK) test_patch(&B, &P, b);")
src = src.replace(old, new)
old2 = "int main(void) {\n  init_ek();"
assert src.count(old2) == 1
src = src.replace(old2, "static FILE *DUMPF = 0; static double DUMPRATE = 0;\nint main(void) {\n  init_ek();\n  { const char *f = getenv(\"P7DUMP\"); if (f) { DUMPF = fopen(f, \"w\"); const char *rr = getenv(\"P7RATE\"); DUMPRATE = rr ? atof(rr) : 0.01; } }")
src = src.replace("    fflush(stdout);\n  }\n  return 0;", "    fflush(stdout); if (DUMPF) fflush(DUMPF);\n  }\n  if (DUMPF) fclose(DUMPF);\n  return 0;")
open('Borsuk/agents/simplex8/p7audit/p7probe.c', 'w').write(src)
print('ok')
