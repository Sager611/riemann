"""Build Borsuk/agents/lean6/t4cert.c from agent crux's certifier Borsuk/agents/crux/t4vert.c (T4, r0 = 0.369):
same search and same interval bounds, plus (1) multipliers rounded to the dyadic grid 2^-GK before every bound
evaluation (so the certificate data are short exact integers), (2) the winning candidate pair of every accepted
patch written to the file in env T4CERT (preorder tree per face: 'N' = split into 8 children, 'L' = leaf with the
two candidates in the unified rule format of T4_LEAN_PLAN.md, 'F' = failure). Agent lean6.
Usage: uv run --no-project python Borsuk/agents/lean6/make_t4cert.py"""
import pathlib

D = pathlib.Path(__file__).resolve().parent
src = (D.parent / 'crux' / 't4vert.c').read_text()


def rep(old: str, new: str, count: int = 1) -> None:
    global src
    assert src.count(old) == count, (old, src.count(old))
    src = src.replace(old, new)


rep('#include <string.h>\n', '#include <string.h>\n'
    '// lean6: dyadic rounding of multipliers and certificate output\n'
    'static int GK = 28; static FILE *CERT = NULL;\n'
    'static double rnd(double x) { return ldexp(nearbyint(ldexp(x, GK)), -GK); }\n'
    'static long long I64(double x) { double y = ldexp(x, GK); if (y != nearbyint(y) || fabs(y) > 9e15) { fprintf(stderr, "off-grid %a\\n", x); exit(3); } return (long long) y; }\n')
rep('static void make_cand(const Sup *S, int cell, const double *d0, double dz0, Cand *Cd) {',
    'static void round_cand(Cand *Cd) {\n'
    '  for (int k = 0; k < 5; k++) Cd->th[k] = rnd(Cd->th[k]);\n'
    '  for (int j = 0; j < 3; j++) { Cd->nu0[j] = rnd(Cd->nu0[j]); Cd->d0[j] = rnd(Cd->d0[j]); }\n'
    '  Cd->dz0 = rnd(Cd->dz0); Cd->mut0 = rnd(Cd->mut0); Cd->muc0 = rnd(Cd->muc0);\n'
    '  double Th = 0; for (int k = 0; k < 5; k++) Th += Cd->th[k]; if (!(Th > 0)) Cd->ok = 0;\n'
    '}\n'
    'static void make_cand(const Sup *S, int cell, const double *d0, double dz0, Cand *Cd) {')
rep('  if (!isfinite(Cd->mut0) || !isfinite(Cd->muc0) || !isfinite(Cd->dz0)) Cd->ok = 0;\n}',
    '  if (!isfinite(Cd->mut0) || !isfinite(Cd->muc0) || !isfinite(Cd->dz0)) Cd->ok = 0;\n  if (Cd->ok) round_cand(Cd);\n}')
rep('      for (int j = 0; j < 3; j++) Cb.d0[j] = dc[j]; Cb.dz0 = dzc;',
    '      Cb.th[0] = rnd(Cb.th[0]); if (!(Cb.th[0] > 0)) continue;\n'
    '      for (int j = 0; j < 3; j++) Cb.d0[j] = dc[j]; Cb.dz0 = dzc;')
# unified candidate output (T4_LEAN_PLAN.md): th0..th4, then (f_j, k_j) j = 0..2, (ft, kt), (fb, kb); integers in units 2^-GK
emit = r'''
static void emit_cand(const Cand *Cd) {
  long long th[5] = {0, 0, 0, 0, 0}, k[3] = {0, 0, 0}, kt = 0, kb = 0; int f[3] = {0, 0, 0}, ft = 0, fb = 0;
  if (Cd->poly) { for (int j = 0; j < 3; j++) f[j] = 1; if (Cd->poly == 1) ft = 1; else fb = 1; }
  else if (Cd->exact) { th[0] = I64(Cd->th[0]); for (int j = 0; j < 3; j++) f[j] = Cd->fz[j];
    if (Cd->cell == 0) { if (Cd->fzt) ft = 1; else if (Cd->fzc) fb = 1; } else { if (Cd->fzc) ft = 1; } }
  else { for (int i = 0; i < 5; i++) th[i] = I64(Cd->th[i]);
    if (Cd->cell == 0) { for (int j = 0; j < 3; j++) { f[j] = Cd->fz[j]; k[j] = f[j] ? I64(Cd->nu0[j] + Cd->d0[j]) : I64(Cd->nu0[j]); }
      ft = Cd->fzt; kt = ft ? I64(Cd->mut0 - Cd->dz0) : I64(Cd->mut0); fb = Cd->fzc; kb = fb ? I64(Cd->muc0 + Cd->dz0) : I64(Cd->muc0); }
    else { ft = Cd->fzc; kt = ft ? I64(Cd->muc0 - Cd->dz0) : I64(Cd->muc0); } }
  fprintf(CERT, " %lld %lld %lld %lld %lld %d %lld %d %lld %d %lld %d %lld %d %lld", th[0], th[1], th[2], th[3], th[4],
    f[0], k[0], f[1], k[1], f[2], k[2], ft, kt, fb, kb);
}
static void emit_leaf(const Cand *a, const Cand *b) { if (!CERT) return; fprintf(CERT, "L"); emit_cand(a); emit_cand(b); fprintf(CERT, "\n"); }
static void emit_tok(const char *t) { if (CERT) fprintf(CERT, "%s\n", t); }
'''
rep('// certify one patch: face (ax, sg), centre v0 (4-vector), half-width sig on the free coordinates\n',
    emit + '// certify one patch: face (ax, sg), centre v0 (4-vector), half-width sig on the free coordinates\n')
rep('  NPATCH++; if (NPATCH > MAXPATCH) return 0;', '  NPATCH++; if (NPATCH > MAXPATCH) { emit_tok("F"); return 0; }')
rep('  double best = INFINITY;\n', '  double best = INFINITY; int BA = -1, BB = -1;\n')
rep('      if (good && wst < best) best = wst; }', '      if (good && wst < best) { best = wst; BA = a; BB = b; } }')
rep('  if (isfinite(best) && best < -1e-12) { if (best > WORST) WORST = best; return 1; }',
    '  if (isfinite(best) && best < -1e-12) { if (best > WORST) WORST = best; emit_leaf(&cp[BA], &cm[BB]); return 1; }')
rep('  if (sig <= MINSIG) { NFAIL++;', '  if (sig <= MINSIG) { NFAIL++; emit_tok("F");')
rep('  double h = sig / 2; int ok = 1;\n', '  double h = sig / 2; int ok = 1; emit_tok("N");\n')
rep('    long n0 = NPATCH, f0 = NFAIL; int ok = 1;\n',
    '    long n0 = NPATCH, f0 = NFAIL; int ok = 1;\n'
    '    if (CERT) fprintf(CERT, "FACE %d %d %d\\n", cell, ax, sg); emit_tok("N");\n')
rep('  MINSIG = minsig; MAXPATCH = maxpatch; VERB = verbose;',
    '  MINSIG = minsig; MAXPATCH = maxpatch; VERB = verbose;\n'
    '  { const char *g = getenv("T4GRID"); if (g) GK = atoi(g); const char *cf = getenv("T4CERT"); if (cf) { CERT = fopen(cf, "w"); if (!CERT) return 1; } }')
rep('  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) T3[i][j] = Li[j][i];\n',
    '  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) T3[i][j] = Li[j][i];\n'
    '  if (CERT) { fprintf(CERT, "T4CERT GK %d R0 %a DMAX %a C %a ZT %a\\nT3", GK, R0, DMAX, C_, ZT);\n'
    '    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) fprintf(CERT, " %a", T3[i][j]); fprintf(CERT, "\\n"); }\n')
rep('  printf("%s  total patches %ld\\n", allok ? "ALL OK" : "FAIL", NPATCH);',
    '  printf("%s  total patches %ld\\n", allok ? "ALL OK" : "FAIL", NPATCH);\n  if (CERT) { fprintf(CERT, "END %s\\n", allok ? "OK" : "FAIL"); fclose(CERT); }')
(D / 't4cert.c').write_text('// t4cert.c: generated by Borsuk/agents/lean6/make_t4cert.py from Borsuk/agents/crux/t4vert.c (agent lean6).\n' + src)
print('wrote t4cert.c', len(src.splitlines()), 'lines')
