You are a fresh referee (second round). Decide whether the following theorem and its computer-assisted proof are correct and complete. A first referee found two gaps, now addressed: (1) nonfinite values (NaN) could falsely pass -> the certifier is now fail-closed (all sign checks are written as !(x >= 0) / !(x <= 0), every bound and corner value must be finite, a patch is accepted only if its best bound is finite and < -1e-12); (2) the decimal C = -0.22 was not exactly representable -> now C = -7/32 and D = 1653/16384 (exact binary64), with D >= 12/119 = d4(0.369) checked in exact rationals. Report: VERDICT (NO GAPS / GAPS), then a numbered list of remaining gaps (where, why it breaks the proof, fix). Be concise. Do not run anything; you may read /Users/adriansager/playground/riemann/Borsuk/agents/crux/t4vert.c for context; key excerpts below.

=== NOTE ===
# Theorem T4: four contacts, r ≥ 0.369 — the cap rule splits K into five parts (agent crux)

Status: CERTIFIED (interval-arithmetic certificate, t4vert.c), proof below; reviewer verdict: see STATUS.md.

## Statement
Let K ⊂ ℝ⁴ be compact, diam K = 1, with smallest enclosing ball B(o, R), r = R² ≥ r₀ = 0.369. Suppose K contains four
contacts p₁, …, p₄ (|p_i − o| = R), affinely independent, with o ∈ conv{p₁, …, p₄}. Let H be their affine hull (a 3-space
through o) and n a unit normal of H, signed so that max_{x∈K} ⟨x − o, n⟩ ≤ ½ (possible: the width of K in direction n is at
most diam K = 1). Put C = −7/32 (= −0.21875, exactly representable) and
- A₀ = {x ∈ K : ⟨x − o, n⟩ ≤ C} (the deep cap),
- A_i = {x ∈ K : ⟨x − o, n⟩ ≥ C, ⟨x − o, p_i − p_j⟩ ≥ 0 for all j} (i = 1..4; cylinder over the Voronoi cell of p_i in H).
Then A₀ ∪ … ∪ A₄ = K and diam A_i < 1 for every i. (Four-contact sets have r ≤ 3/8 by Jung in ℝ³, so T4 covers the
four-contact case for r ∈ [0.369, 3/8].)

Sharpness (numerical): the rule fails below r ≈ 0.3685 (vertex configuration value 1.00008 at r₀ = 0.368, C = −0.23);
adversary (8-point diameter-1 sets incl. frame witnesses): 0.988–0.990 at r = 0.37, 1.012 at r = 0.365.

## Proof
**(a) Outer bodies.** K ⊂ Ω = B(o, R) ∩ ⋂_i B(p_i, 1) ∩ {⟨x − o, n⟩ ≤ ½}. So A₀ ⊂ CAP = Ω ∩ {⟨x−o,n⟩ ≤ C} and A_i ⊂ CYL_i =
Ω ∩ {⟨x−o,n⟩ ≥ C} ∩ V_i. The Voronoi cells V_i of the p_i in H, extended along n, and the two half-spaces cover ℝ⁴. It suffices
to show diam CAP < 1 and diam CYL_i < 1; by relabelling (the configuration space below is S₄-invariant) diam CYL₁ < 1.

**(b) Coordinates.** o = 0, H = ℝ³ × {0}, n = e₄, x = (y, z), q_i := p_i ∈ ℝ³, |q_i|² = r. Defects s_ab = 1 − |q_a − q_b|² ∈ [0, 1]
(six numbers; edges ≤ 1 as diam K = 1). e_j = q_{j+1} − q₁ (j = 1, 2, 3), E = Gram(e_j): E_jk = (q_{1,j+1} + q_{1,k+1} − q_{j+1,k+1})/2
with q_ab = 1 − s_ab, so E is affine in s; ε = diag E. Write y = q₁ + Σ γ_j e_j. Since |q₁|² = |q_{j+1}|² = r,
⟨q₁, e_j⟩ = −ε_j/2, and
- |y − q₁|² = γᵀEγ, |y − q_{j+1}|² = γᵀEγ − 2(Eγ)_j + ε_j, |y|² = r − ⟨γ, ε⟩ + γᵀEγ,
- a_j := ⟨y, q₁ − q_{j+1}⟩ = ε_j/2 − (Eγ)_j.
Hence (r cancels) CYL₁ = {S0: ⟨γ,ε⟩ − γᵀEγ − z² ≥ 0; S1: 1 − γᵀEγ − z² ≥ 0; S_{j+1}: 1 − γᵀEγ + 2(Eγ)_j − ε_j − z² ≥ 0;
a ≥ 0; C ≤ z ≤ ½} and CAP = {S0, …, S4; z ≤ C}: both depend on the configuration only through s. In the coordinates (a, z)
(affine bijection, E ≻ 0): |x − x′|² = (a − a′)ᵀE⁻¹(a − a′) + (z − z′)².

**(c) Diameter criterion.** For a compact B in these coordinates and (d, d_z) ≠ 0 put h_B(d, d_z) = max_B ⟨d, a⟩ + d_z z and
N(d, d_z) = (dᵀEd + d_z²)^{1/2} (the dual norm). Cauchy–Schwarz gives width ≤ diam·N, and the pair realising the diameter gives
equality for (d, d_z) = (E⁻¹(a − a′), z − z′). So diam B = max_{(d,d_z)≠0} [h_B(d,d_z) + h_B(−d,−d_z)]/N(d,d_z), and diam B < 1
iff Φ(d, d_z) := h_B(d,d_z) + h_B(−d,−d_z) − N(d,d_z) < 0 for all (d, d_z) ≠ 0 (Φ is 1-homogeneous; compactness).

**(d) Lemma D4 (dual bound).** For θ₀..θ₄ ≥ 0 with Θ = Σθ > 0, ν ∈ ℝ³₊ (CYL only), μ_t, μ_c ≥ 0 (multipliers of z ≤ ½ and
z ≥ C for CYL, of z ≤ C for CAP):
 h(d, d_z) ≤ G = [wᵀEw − 2θ₀⟨w, ε⟩ + θ₀²F + ζ²]/(4Θ) + ⟨d + ν, ε⟩/2 + θ₁ + Σ_j θ_{j+1}(1 − ε_j) + K_z,
with w = d + ν − 2(θ₂, θ₃, θ₄), F = εᵀE⁻¹ε, ζ = d_z − μ_t + μ_c, K_z = μ_t/2 − μ_c C (CYL), resp. ζ = d_z − μ_c, K_z = μ_c C (CAP).
Proof: on the cell, ⟨d, a⟩ + d_z z ≤ L(γ, z) := ⟨d, a⟩ + d_z z + Σ ν_j a_j + Σ θ·(constraints) + Σ μ·(constraints). Substituting
a = ε/2 − Eγ: L = −⟨Ew − θ₀ε, γ⟩ − Θ γᵀEγ + ζ z − Θ z² + const, whose maximum over (γ, z) ∈ ℝ⁴ is G (complete the squares;
(Ew − θ₀ε)ᵀE⁻¹(Ew − θ₀ε) = wᵀEw − 2θ₀⟨w, ε⟩ + θ₀²F). Degenerate exact cases (Θ = 0 allowed when the γ- and z-coefficients
vanish identically): (P) for CYL with ν = −d ≥ 0, θ = 0, μ_t = d_z ≥ 0 (resp. μ_c = −d_z ≥ 0): G = d_z·½ (resp. d_z·C).

**(e) Lemma S4 (configurations lie in a simplex).** g(s) := max_{μ∈Δ₃} Σ_{a<b} μ_aμ_b(1 − s_ab) equals r for every
configuration (identity Σ_a μ_a|q_a|² = Σ_{a<b} μ_aμ_b|q_a − q_b|² + |Σ_a μ_a q_a|², equality at the barycentric weights of o,
which exist as o ∈ conv{q_a}). g is convex (max of affine). On F_T = {s ≥ 0, Σ s = T} its maximum is at a vertex T e_k, where
for T ≤ 1 (strictly concave in μ, symmetric optimum μ_a = μ_b = 1/(2(2+T))) g = (3 + T)/(4(2 + T)), strictly decreasing; for
T ≥ 1, g(T e_k) ≤ g(e_k) = 1/3. Hence r ≥ r₀ implies Σ s ≤ d₄(r₀) = (3 − 8r₀)/(4r₀ − 1) (= 0.1008403 at r₀ = 0.369), i.e.
s ∈ Δ := conv{0, D e₁, …, D e₆} for any D ≥ d₄(r₀); the certificate uses D = 1653/16384 = 0.10089111328125 (exact
binary64; D ≥ d₄(0.369) = 12/119 checked in exact rationals: 12·16384 = 196608 < 1653·119 = 196707).

**(f) Lemma V4 (vertex reduction).** Fix rules giving the multipliers as affine functions of (d, d_z), independent of s. Then
Ψ_s(d, d_z) = G₊(s; d, d_z) + G₋(s; −d, −d_z) − N_s(d, d_z) is convex in s on Δ: G is affine in s except θ₀²F(s)/(4Θ), and
F(s) = ε(s)ᵀE(s)⁻¹ε(s) is a matrix-fractional function of the affine map s ↦ (ε(s), E(s)), jointly convex where E ≻ 0;
E(s) ≻ 0 on Δ because E is affine and certified ≻ 0 (interval leading minors) at the 7 vertices; N_s = (affine)^{1/2} is
concave in s. So max_Δ Ψ = max over the 7 vertices.

**(g) Direction patches.** (d, d_z) = (T v₀₋₂, v₃) with T = L⁻ᵀ (L = Cholesky factor of the regular-tetrahedron E, exact
double entries, upper-triangular with positive diagonal, hence invertible) and v on the surface of [−1, 1]⁴ (8 faces). A patch
is v₀ + [−σ, σ]³ on the three free coordinates. For fixed s and fixed rules, G₊ + G₋ is a convex quadratic in δ (w, ζ affine,
E ≻ 0), and −N_s(d) ≤ −N_s(d₀) − ⟨∇N_s(d₀), d − d₀⟩ (N_s is a norm, hence convex); so the bound is a convex function of δ,
maximal at one of the 8 corners. Validity of the multipliers (ν, μ ≥ 0, affine in d) is checked at the 8 corners.
**Certificate (t4vert.c):** for every patch, some pair of rules (from barrier support solutions at the 7 vertices and the
patch centre/corners, frozen on the active linear constraints; plus exact ball/partial-ball and polyhedral rules) gives an
upper bound < −10⁻¹² at all 7 vertices × 8 corners, evaluated in interval arithmetic with outward rounding (nextafter after
every operation). Patches are refined by halving σ (minimum 1/256).
All inputs (C = −7/32, ½, D, the vertex defects) are exact binary64 numbers, so the interval computation starts from exact data.
Fail-closed: a candidate, bound or corner value that is not finite (NaN/∞), a nonpositive Θ, or a multiplier interval not
certified ≥ 0 rejects the candidate/pair; a patch is accepted only if its best bound is finite and < −10⁻¹².
Result: r₀ = 0.369, D = 1653/16384, C = −7/32: ALL OK, 23,440 patches (both cells, all 8 faces), 2 min 43 s.
(Earlier, non-fail-closed runs: r₀ = 0.37 with C = −0.22 and r₀ = 0.372 with C = −0.21 also passed.)

**(h) Conclusion.** For every configuration (s ∈ Δ) and every direction, Φ ≤ Ψ < 0, so diam CYL₁, diam CAP < 1. ∎

## Checks (not part of the proof)
- Test mode (T4TEST=20): 239,720 random (direction in patch, configuration = random convex combination of vertices) samples:
  true Φ ≤ certified patch bound − 0.0032 everywhere; largest true Φ −0.020 (r₀ = 0.372).
- Independent 4D check (t4_random_check.py, SLSQP, 40 random configurations of Δ at r₀ = 0.369): largest cell 0.9930.
- Vertex values (t4_vertex_check.py): r₀ = 0.369, C = −0.22: regular 0.9792, short-edge vertices 0.99596.

## Reproduce
`clang -O2 -o t4vert Borsuk/agents/crux/t4vert.c -lm; echo '0.369 0.10089111328125 -0.21875 0.5 0.00390625 2000000 0' | ./t4vert`
(input: r₀ D C ZT minσ maxpatch verbose) → last line "ALL OK  total patches 23440" (≈ 3 min, single thread, < 10 MB).
Outputs: Borsuk/agents/crux/cert/t4_0.369.out, t4_0.370.out, t4_0.372.out.


=== VERTEX DATA (interval) ===
static int setup_vertex(int v) {
  I q[4][4]; for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) q[a][b] = mk(a == b ? 0.0 : 1.0);
  if (v > 0) { int a = PR[v-1][0], b = PR[v-1][1]; q[a][b] = q[b][a] = sub(mk(1.0), mk(DMAX)); }
  Vert *X = &V[v];
  for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
    if (j == k) X->E[j][k] = q[0][j+1];
    else X->E[j][k] = mul(mk(0.5), sub(add(q[0][j+1], q[0][k+1]), q[j+1][k+1])); }
  for (int j = 0; j < 3; j++) X->eps[j] = X->E[j][j];
  for (int j = 0; j < 3; j++) { X->epsd[j] = 0.5 * (X->eps[j].lo + X->eps[j].hi); for (int k = 0; k < 3; k++) X->Ed[j][k] = 0.5 * (X->E[j][k].lo + X->E[j][k].hi); }
  // positive definiteness by leading principal minors (interval)
  I m1 = X->E[0][0], m2 = sub(mul(X->E[0][0], X->E[1][1]), mul(X->E[0][1], X->E[1][0]));
  I c00 = sub(mul(X->E[1][1], X->E[2][2]), mul(X->E[1][2], X->E[2][1])), c01 = sub(mul(X->E[1][0], X->E[2][2]), mul(X->E[1][2], X->E[2][0])),
    c02 = sub(mul(X->E[1][0], X->E[2][1]), mul(X->E[1][1], X->E[2][0]));
  I det = add(sub(mul(X->E[0][0], c00), mul(X->E[0][1], c01)), mul(X->E[0][2], c02));
  if (!(m1.lo > 0 && m2.lo > 0 && det.lo > 0)) return 0;
  // F = eps' adj(E) eps / det  (adjugate of a symmetric 3x3)
  I A[3][3]; const I (*E)[3] = (const I (*)[3])X->E;
  A[0][0] = sub(mul(E[1][1], E[2][2]), mul(E[1][2], E[2][1])); A[1][1] = sub(mul(E[0][0], E[2][2]), mul(E[0][2], E[2][0]));
  A[2][2] = sub(mul(E[0][0], E[1][1]), mul(E[0][1], E[1][0])); A[0][1] = A[1][0] = sub(mul(E[0][2], E[2][1]), mul(E[0][1], E[2][2]));
  A[0][2] = A[2][0] = sub(mul(E[0][1], E[1][2]), mul(E[0][2], E[1][1])); A[1][2] = A[2][1] = sub(mul(E[0][2], E[1][0]), mul(E[0][0], E[1][2]));
  I s = mk(0); for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) s = add(s, mul(X->eps[j], mul(A[j][k], X->eps[k])));
  X->F = dvd(s, det); return 1;
}

=== CANDIDATES FROM BARRIER SOLVES ===
static void make_cand(const Sup *S, int cell, const double *d0, double dz0, Cand *Cd) {
  memset(Cd, 0, sizeof *Cd); Cd->cell = cell; Cd->ok = 1;
  for (int k = 0; k < 5; k++) Cd->th[k] = S->th[k] > 1e-11 ? S->th[k] : 0.0;
  for (int j = 0; j < 3; j++) { Cd->d0[j] = d0[j]; }
  Cd->dz0 = dz0;
  if (cell == 0) { for (int j = 0; j < 3; j++) { Cd->nu0[j] = S->nu[j]; Cd->fz[j] = (S->a[j] < 1e-6); if (!Cd->fz[j] && S->nu[j] < 1e-9) Cd->nu0[j] = 0; }
    Cd->mut0 = S->mut; Cd->fzt = (ZT - S->z < 1e-6); if (!Cd->fzt && S->mut < 1e-9) Cd->mut0 = 0;
    Cd->muc0 = S->muc; Cd->fzc = (S->z - C_ < 1e-6); if (!Cd->fzc && S->muc < 1e-9) Cd->muc0 = 0; }
  else { Cd->muc0 = S->muc; Cd->fzc = (C_ - S->z < 1e-6); if (!Cd->fzc && S->muc < 1e-9) Cd->muc0 = 0; }
  double Th = 0; for (int k = 0; k < 5; k++) Th += Cd->th[k]; if (!(Th >= 1e-6)) Cd->ok = 0;
  for (int k = 0; k < 5; k++) if (!isfinite(Cd->th[k])) Cd->ok = 0; for (int j = 0; j < 3; j++) if (!isfinite(Cd->nu0[j]) || !isfinite(Cd->d0[j])) Cd->ok = 0;
  if (!isfinite(Cd->mut0) || !isfinite(Cd->muc0) || !isfinite(Cd->dz0)) Cd->ok = 0;
}

=== FALLBACK EXACT CANDIDATES (ball / partial ball, exact=1) and polyhedral (poly) ===
    if (pass == 0) for (int sgn = 1; sgn >= -1; sgn -= 2) {   // fallback 'ball' candidates: circumball + the z-bound on the side of dz
      double dc[3] = {sgn * dd[8][0], sgn * dd[8][1], sgn * dd[8][2]}, dzc = sgn * vc[8][3];
      double nE = 0; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) nE += dc[j] * V[0].Ed[j][k] * dc[k];
      for (int variant = 0; variant < 2; variant++) {
      Cand Cb; memset(&Cb, 0, sizeof Cb); Cb.ok = 1; Cb.exact = 1; Cb.cell = cell; Cb.th[0] = fmax(sqrt(fmax(nE, 0)) / (2 * sqrt(0.375)), 1e-7);
      if (variant == 1) {   // partial ball: freeze the bisectors with d_j < 0 at all corners (nu_j = -d_j), circumball for the rest
        if (cell != 0) continue;
        int nf = 0; double mxfree = 0;
        for (int j = 0; j < 3; j++) { int neg_all = 1; for (int c = 0; c < 8; c++) if (sgn * dd[c][j] >= 0) neg_all = 0; if (neg_all) { Cb.fz[j] = 1; Cb.nu0[j] = -dc[j]; nf++; } }
        if (nf == 0) continue;
        for (int c = 0; c < 8; c++) { double wf[3]; for (int j = 0; j < 3; j++) wf[j] = Cb.fz[j] ? 0 : sgn * dd[c][j]; double q = 0; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) q += wf[j] * V[0].Ed[j][k] * wf[k]; if (q > mxfree) mxfree = q; }
        Cb.th[0] = fmax(sqrt(mxfree) / (2 * sqrt(0.375)), 1e-7); }
      for (int j = 0; j < 3; j++) Cb.d0[j] = dc[j]; Cb.dz0 = dzc;
      if (cell == 0) { if (dzc > 0) { Cb.mut0 = dzc; Cb.fzt = 1; } else { Cb.muc0 = -dzc; Cb.fzc = 1; } }
      else if (dzc > 0) { Cb.muc0 = dzc; Cb.fzc = 1; }
      if (sgn > 0) { cp[np] = Cb; int a = np++;
        for (int w = 0; w < NV; w++) { okp[a][w] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[w], &cp[a], dI[c], dzI[c], &G)) { okp[a][w] = 0; break; } Gp[a][w][c] = G.hi; } } }
      else { cm[nm] = Cb; int a = nm++;
        for (int w = 0; w < NV; w++) { okm[a][w] = 1; for (int c = 0; c < 8; c++) { I mdI[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[w], &cm[a], mdI, neg(dzI[c]), &G)) { okm[a][w] = 0; break; } Gm[a][w][c] = G.hi; } } } } }
    if (pass == 0 && cell == 0) for (int pl = 1; pl <= 2; pl++) {
      memset(&cp[np], 0, sizeof(Cand)); cp[np].ok = 1; cp[np].cell = 0; cp[np].poly = pl; { int a = np++;
        for (int w = 0; w < NV; w++) { okp[a][w] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[w], &cp[a], dI[c], dzI[c], &G)) { okp[a][w] = 0; break; } Gp[a][w][c] = G.hi; } } }
      memset(&cm[nm], 0, sizeof(Cand)); cm[nm].ok = 1; cm[nm].cell = 0; cm[nm].poly = pl; { int a = nm++;
        for (int w = 0; w < NV; w++) { okm[a][w] = 1; for (int c = 0; c < 8; c++) { I mdI[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[w], &cm[a], mdI, neg(dzI[c]), &G)) { okm[a][w] = 0; break; } Gm[a][w][c] = G.hi; } } } }

=== BOUND ===
static int bound(const Vert *X, const Cand *Cd, const I *d, I dz, I *G) {
  if (Cd->poly) {   // exact polyhedral vertex of CYL on the axis a = 0: nu = -d, theta = 0, z-multiplier = |dz|; G = dz * z*
    for (int j = 0; j < 3; j++) if (!(d[j].hi <= 0)) return 0;
    if (Cd->poly == 1) { if (!(dz.lo >= 0)) return 0; *G = mul(dz, mk(ZT)); }
    else { if (!(dz.hi <= 0)) return 0; *G = mul(dz, mk(C_)); }
    return isfinite(G->lo) && isfinite(G->hi); }
  if (Cd->exact) {   // exact freezing: nu_j = -d_j on frozen bisectors, z-multiplier = +-dz on the frozen z-bound; theta only th0
    for (int j = 0; j < 3; j++) if (Cd->fz[j] && !(d[j].hi <= 0)) return 0;
    I Th = mk(Cd->th[0]); if (!(Th.lo > 0) || !isfinite(Th.hi)) return 0;
    I w[3]; for (int j = 0; j < 3; j++) w[j] = Cd->fz[j] ? mk(0.0) : d[j];
    I wEw = mk(0), we = mk(0); for (int j = 0; j < 3; j++) { we = add(we, mul(w[j], X->eps[j])); for (int k = 0; k < 3; k++) wEw = add(wEw, mul(w[j], mul(X->E[j][k], w[k]))); }
    I zeta = dz, Kz = mk(0);
    if (Cd->cell == 0) { if (Cd->fzt) { if (!(dz.lo >= 0)) return 0; zeta = mk(0); Kz = mul(dz, mk(ZT)); } else if (Cd->fzc) { if (!(dz.hi <= 0)) return 0; zeta = mk(0); Kz = mul(dz, mk(C_)); } }
    else if (Cd->fzc) { if (!(dz.lo >= 0)) return 0; zeta = mk(0); Kz = mul(dz, mk(C_)); }
    I th0 = mk(Cd->th[0]);
    I num = add(add(sub(wEw, mul(mk(2.0), mul(th0, we))), mul(mul(th0, th0), X->F)), mul(zeta, zeta));
    I q = dvd(num, mul(mk(4.0), Th));
    I lin = mk(0); for (int j = 0; j < 3; j++) if (!Cd->fz[j]) lin = add(lin, mul(d[j], X->eps[j])); lin = mul(lin, mk(0.5));
    *G = add(add(q, lin), Kz); return isfinite(G->lo) && isfinite(G->hi); }
  I nu[3]; for (int j = 0; j < 3; j++) { nu[j] = Cd->fz[j] ? sub(mk(Cd->nu0[j]), sub(d[j], mk(Cd->d0[j]))) : mk(Cd->nu0[j]); if (!(nu[j].lo >= 0)) return 0; }
  I mut = mk(0), muc = mk(0);
  if (Cd->cell == 0) { mut = Cd->fzt ? add(mk(Cd->mut0), sub(dz, mk(Cd->dz0))) : mk(Cd->mut0); muc = Cd->fzc ? sub(mk(Cd->muc0), sub(dz, mk(Cd->dz0))) : mk(Cd->muc0); }
  else muc = Cd->fzc ? add(mk(Cd->muc0), sub(dz, mk(Cd->dz0))) : mk(Cd->muc0);
  if (!(mut.lo >= 0) || !(muc.lo >= 0)) return 0;
  if (Cd->cell == 1) { nu[0] = nu[1] = nu[2] = mk(0); }
  I Th = mk(0); for (int k = 0; k < 5; k++) { if (!(Cd->th[k] >= 0) || !isfinite(Cd->th[k])) return 0; Th = add(Th, mk(Cd->th[k])); } if (!(Th.lo > 0)) return 0;
  I w[3]; for (int j = 0; j < 3; j++) w[j] = sub(add(d[j], nu[j]), mk(2 * Cd->th[j+2]));
  I wEw = mk(0), we = mk(0); for (int j = 0; j < 3; j++) { we = add(we, mul(w[j], X->eps[j])); for (int k = 0; k < 3; k++) wEw = add(wEw, mul(w[j], mul(X->E[j][k], w[k]))); }
  I zeta, Kz;
  if (Cd->cell == 0) { zeta = add(sub(dz, mut), muc); Kz = sub(mul(mut, mk(ZT)), mul(muc, mk(C_))); }
  else { zeta = sub(dz, muc); Kz = mul(muc, mk(C_)); }
  I th0 = mk(Cd->th[0]);
  I num = add(add(sub(wEw, mul(mk(2.0), mul(th0, we))), mul(mul(th0, th0), X->F)), mul(zeta, zeta));
  I q = dvd(num, mul(mk(4.0), Th));
  I lin = mk(0); for (int j = 0; j < 3; j++) lin = add(lin, mul(add(d[j], nu[j]), X->eps[j])); lin = mul(lin, mk(0.5));
  I cst = mk(Cd->th[1]); for (int j = 0; j < 3; j++) cst = add(cst, mul(mk(Cd->th[j+2]), sub(mk(1.0), X->eps[j])));
  *G = add(add(add(q, lin), cst), Kz); return isfinite(G->lo) && isfinite(G->hi);
}

=== PATCH: tangent norm bound, candidate evaluation, pairing ===
  double best = INFINITY;
  for (int pass = 0; pass < 2 && !(best < -1e-12); pass++) {
    int c0 = pass == 0 ? 8 : 0, c1 = pass == 0 ? 9 : 8;
    if (pass == 0) for (int sgn = 1; sgn >= -1; sgn -= 2) {   // fallback 'ball' candidates: circumball + the z-bound on the side of dz
      double dc[3] = {sgn * dd[8][0], sgn * dd[8][1], sgn * dd[8][2]}, dzc = sgn * vc[8][3];
      double nE = 0; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) nE += dc[j] * V[0].Ed[j][k] * dc[k];
      for (int variant = 0; variant < 2; variant++) {
      Cand Cb; memset(&Cb, 0, sizeof Cb); Cb.ok = 1; Cb.exact = 1; Cb.cell = cell; Cb.th[0] = fmax(sqrt(fmax(nE, 0)) / (2 * sqrt(0.375)), 1e-7);
      if (variant == 1) {   // partial ball: freeze the bisectors with d_j < 0 at all corners (nu_j = -d_j), circumball for the rest
        if (cell != 0) continue;
        int nf = 0; double mxfree = 0;
        for (int j = 0; j < 3; j++) { int neg_all = 1; for (int c = 0; c < 8; c++) if (sgn * dd[c][j] >= 0) neg_all = 0; if (neg_all) { Cb.fz[j] = 1; Cb.nu0[j] = -dc[j]; nf++; } }
        if (nf == 0) continue;
        for (int c = 0; c < 8; c++) { double wf[3]; for (int j = 0; j < 3; j++) wf[j] = Cb.fz[j] ? 0 : sgn * dd[c][j]; double q = 0; for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) q += wf[j] * V[0].Ed[j][k] * wf[k]; if (q > mxfree) mxfree = q; }
        Cb.th[0] = fmax(sqrt(mxfree) / (2 * sqrt(0.375)), 1e-7); }
      for (int j = 0; j < 3; j++) Cb.d0[j] = dc[j]; Cb.dz0 = dzc;
      if (cell == 0) { if (dzc > 0) { Cb.mut0 = dzc; Cb.fzt = 1; } else { Cb.muc0 = -dzc; Cb.fzc = 1; } }
      else if (dzc > 0) { Cb.muc0 = dzc; Cb.fzc = 1; }
      if (sgn > 0) { cp[np] = Cb; int a = np++;
        for (int w = 0; w < NV; w++) { okp[a][w] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[w], &cp[a], dI[c], dzI[c], &G)) { okp[a][w] = 0; break; } Gp[a][w][c] = G.hi; } } }
      else { cm[nm] = Cb; int a = nm++;
        for (int w = 0; w < NV; w++) { okm[a][w] = 1; for (int c = 0; c < 8; c++) { I mdI[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[w], &cm[a], mdI, neg(dzI[c]), &G)) { okm[a][w] = 0; break; } Gm[a][w][c] = G.hi; } } } } }
    if (pass == 0 && cell == 0) for (int pl = 1; pl <= 2; pl++) {
      memset(&cp[np], 0, sizeof(Cand)); cp[np].ok = 1; cp[np].cell = 0; cp[np].poly = pl; { int a = np++;
        for (int w = 0; w < NV; w++) { okp[a][w] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[w], &cp[a], dI[c], dzI[c], &G)) { okp[a][w] = 0; break; } Gp[a][w][c] = G.hi; } } }
      memset(&cm[nm], 0, sizeof(Cand)); cm[nm].ok = 1; cm[nm].cell = 0; cm[nm].poly = pl; { int a = nm++;
        for (int w = 0; w < NV; w++) { okm[a][w] = 1; for (int c = 0; c < 8; c++) { I mdI[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[w], &cm[a], mdI, neg(dzI[c]), &G)) { okm[a][w] = 0; break; } Gm[a][w][c] = G.hi; } } } }
    for (int v = 0; v < NV; v++) for (int cc = c0; cc < c1; cc++) { Sup S; double md[3] = {-dd[cc][0], -dd[cc][1], -dd[cc][2]};
      if (support(&V[v], cell, dd[cc], vc[cc][3], &S) && (make_cand(&S, cell, dd[cc], vc[cc][3], &cp[np]), cp[np].ok)) { int a = np++;
        for (int w = 0; w < NV; w++) { okp[a][w] = 1; for (int c = 0; c < 8; c++) { I G; if (!bound(&V[w], &cp[a], dI[c], dzI[c], &G)) { okp[a][w] = 0; break; } Gp[a][w][c] = G.hi; } } }
      if (support(&V[v], cell, md, -vc[cc][3], &S) && (make_cand(&S, cell, md, -vc[cc][3], &cm[nm]), cm[nm].ok)) { int a = nm++;
        for (int w = 0; w < NV; w++) { okm[a][w] = 1; for (int c = 0; c < 8; c++) { I mdI[3] = {neg(dI[c][0]), neg(dI[c][1]), neg(dI[c][2])}; I G; if (!bound(&V[w], &cm[a], mdI, neg(dzI[c]), &G)) { okm[a][w] = 0; break; } Gm[a][w][c] = G.hi; } } } }
    for (int a = 0; a < np; a++) for (int b = 0; b < nm; b++) { double wst = -INFINITY; int good = 1;
      for (int v = 0; v < NV && good; v++) { if (!okp[a][v] || !okm[b][v]) { good = 0; break; }
        for (int c = 0; c < 8; c++) { double val = nextafter(nextafter(Gp[a][v][c] + Gm[b][v][c], INFINITY) - Nb[v][c], INFINITY); if (!isfinite(val)) { good = 0; break; } if (val > wst) wst = val; } }
      if (good && wst < best) best = wst; }
  }
  if (getenv("T4PDBG") && sig <= MINSIG && !(best < -1e-12)) {
    printf("  patch dbg: np %d nm %d\n", np, nm);
    for (int a = 0; a < np; a++) { printf("   +cand %d th0 %.3g Th %.3g fz %d%d%d fzt %d fzc %d:", a, cp[a].th[0], cp[a].th[0]+cp[a].th[1]+cp[a].th[2]+cp[a].th[3]+cp[a].th[4], cp[a].fz[0], cp[a].fz[1], cp[a].fz[2], cp[a].fzt, cp[a].fzc);
      for (int v = 0; v < NV; v++) { if (!okp[a][v]) { printf(" X"); continue; } double mx = -INFINITY; for (int c = 0; c < 8; c++) if (Gp[a][v][c] > mx) mx = Gp[a][v][c]; printf(" %.4f", mx); } printf("\n"); }
    for (int a = 0; a < nm; a++) { printf("   -cand %d th0 %.3g fz %d%d%d fzt %d fzc %d:", a, cm[a].th[0], cm[a].fz[0], cm[a].fz[1], cm[a].fz[2], cm[a].fzt, cm[a].fzc);
      for (int v = 0; v < NV; v++) { if (!okm[a][v]) { printf(" X"); continue; } double mx = -INFINITY; for (int c = 0; c < 8; c++) if (Gm[a][v][c] > mx) mx = Gm[a][v][c]; printf(" %.4f", mx); } printf("\n"); }
    for (int v = 0; v < NV; v++) { printf("   Nb v%d:", v); for (int c = 0; c < 8; c++) printf(" %.4f", Nb[v][c]); printf("\n"); }
  }

Conventions: th[0] circumball S0, th[1] sphere around q1, th[2..4] spheres around q2..q4; nu[j] for bisector a_j >= 0; CYL: mut for z <= ZT (=1/2), muc for z >= C; CAP: muc for z <= C. Interval ops add/sub/mul/dvd/isq round outward with nextafter; dvd returns [-inf, inf] if the divisor interval contains 0. Directions: d = T3 v[0..2] (T3 exact upper-triangular doubles with positive diagonal), dz = v[3], v on the surface of [-1,1]^4, patches are sub-boxes of the faces.