# icert — independent re-certifier for P7 boxes (simplex8 audit), method and soundness

Code: p7audit/icert.c, v2 (sha256 245147686485622b…; own code, it shares no source with p7cert.c). v2 fixes three
findings of the code review of v1 (02:00 UTC): exact K in the residual, NaN fail-closed, minsig guard. All results quoted
are from v2. Driver: p7audit_icert.py. AWS job: p7audit/aws_icert.sh.

## Claim per box B ⊂ [0, DMAX]¹⁰
s_ab = 1 − |p_a − p_b|² for labels 0..4; label 0 is the cell.

For every **admissible** s ∈ B and every direction d ≠ 0,
  Φ(d, s) = h_s(d) + h_s(−d) − ‖d‖_{E(s)} < 0, hence diam K′₀(s) < 1.
- Admissible: the 5 contacts are affinely independent, the circumcentre weights λ are > 0, and r ≥ r₀.
- s ≥ 0 because q ≤ 1.

## Coordinates (all affine in s)
- x = p₀ + Σγ_je_j, with e_j = p_j − p₀ and E = Gram(e) ≻ 0.
- ε_j = E_jj.
- a(γ) = ε/2 − Eγ. Then 2a_j = |x − p_j|² − |x − p₀|², and a_j = ⟨x − o, p₀ − p_j⟩.
- c_j(γ) = γᵀEγ − 2(Eγ)_j + ε_j − 1 = |x − p_j|² − 1.
- K′₀ = {a ≥ 0, c ≤ 0}.
- h_s(d) = max_{K′₀}⟨d, a⟩. The diameter of K′₀ in a-coordinates is max_d (h(d) + h(−d))/‖d‖_E, since |x − y| = ‖a_x − a_y‖_{E⁻¹}.
- Φ is positively homogeneous of degree 1.

## Directions
- T is any double matrix with ‖ST − I‖_F < ½ for some double S. This is checked in interval arithmetic, so T is invertible.
- Every d ≠ 0 is a positive multiple of Tv with v on the surface of the cube [−1, 1]⁴.
- The 8 facets are split recursively into sub-cubes (patches) v = v₀ + Σ_iδ_ie_{fr(i)}, |δ_i| ≤ σ. On a patch, d = d₀ + Dδ, with
  d₀ = Tv₀ (interval) and D = the free columns of T (exact doubles).
- Patch centres and half-widths are dyadic numbers ≥ minsig/2 in [−1, 1]. minsig = 2⁻¹¹ in all runs; the code rejects
  minsig < 2⁻⁴⁰. So v₀ ± σ/2 is exact and the 8 children tile the parent.
- T = E(s_c)^{−1/2} via Jacobi. It is heuristic: only invertibility matters.

## Upper bounds for h_s(d), valid for all admissible s ∈ B and all d in the patch
**Z.** If d_j ≤ 0 on the patch for all j, then h ≤ 0, because a ≥ 0 on K′₀.

**P.** h ≤ Rx·Σ_j max_patch(d_j)⁺, with Rx ≥ √(1 − r₀).
- On K′₀, 0 ≤ a_j ≤ |x − o|·|p₀ − p_j| ≤ |x − o|.
- Σ_aλ_a|x − p_a|² = |x − o|² + r ≤ 1 gives |x − o| ≤ √(1 − r).

**Dual.** For ν, θ ≥ 0 with Θ = Σθ > 0, L(γ) = ⟨d + ν, a(γ)⟩ − Σθ_jc_j(γ) ≥ ⟨d, a⟩ on K′₀.
- L is a concave quadratic: Hessian −2ΘE, gradient −E(w + 2Θγ), with w = d + ν − 2θ.
- For ANY point g: max_γ L = L(g) + rᵀEr/(4Θ), with r = w + 2Θg.

**Q.** Take g = −w/(2Θ), so r = 0: max L = G := wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ.
- θ and ν⁰ are fixed doubles (barrier heuristic).
- On the masked set of j (near-active a_j), ν_j(d) = ν_j⁰ − (Dδ)_j. This is ≥ 0 because ν_j⁰ ≥ Σ_i|D_ji|σ is checked (rounded up).
- So w = w₀ + P(Dδ), where P_j = 0 on the masked j (the cancelled coordinates) and P_j = 1 elsewhere, and G = c(s) + b(s)ᵀδ + δᵀQ(s)δ, where:
  - c(s) = w₀ᵀEw₀/(4Θ) + ⟨w₀, ε⟩/2 + Θ (affine in s);
  - b_i(s) = Σ_jP_jD_ji[(Ew₀)_j/(2Θ) + ε_j/2];
  - Q = (PD)ᵀE(PD)/(4Θ).
- b and Q are enclosed over the box.

**L.** h_s(d) ≤ h_s(d₀) + max_{K′₀}⟨Dδ, a⟩ ≤ G(δ = 0) + Rx‖Dδ‖_E, using ⟨u, a⟩ ≤ ‖u‖_E‖a‖_{E⁻¹} and ‖a‖_{E⁻¹} = |x − o| ≤ Rx.
‖Dδ‖_E ≤ σ√(Σ_{im}|(DᵀED)_im|).

**V (vertex).**
- Setup:
  - g is a double point (Newton-polished vertex) with active sets Z (a_j = 0) and S (c_j = 0), |Z| + |S| = 4, S ≠ ∅.
  - K has columns u_j for j ∈ Z and 2(g − u_j) for j ∈ S, where u_j is a standard unit vector (not an edge vector).
  - Lm ≈ −K⁻¹ (double; any matrix is allowed).
  - In the residual, the exact K is enclosed in intervals: g_i − 1 need not be a double.
  - Multipliers μ(d) = Lm·d. Checked: μ ≥ 0 on the patch, and Θ = Σ_Sμ_j ≥ Θ_min > 0 (rounded down).
  - ν = μ on Z and θ = μ on S.
- Bound:
  - L(g) = ⟨d, a(g)⟩ + Σ_Zμ_ja_j(g) − Σ_Sμ_jc_j(g) = ⟨d, ψ(s)⟩, with ψ = a(g; s) + Lmᵀφ(g; s), where φ_j = a_j (Z) and −c_j (S). ψ is affine in s.
  - r = d + Kμ = (I + K·Lm)d. This is small, since Lm ≈ −K⁻¹.
  - extra ≥ rᵀEr/(4Θ) ≤ (Σ_i|r_i|)²·max_il|E_il|/(4Θ_min).
  - So h ≤ ⟨d₀, ψ(s)⟩ + Σ_iδ_i⟨D_{·i}, ψ(s)⟩ + extra.

## Norm term
- Convexity: ‖d₀ + Dδ‖_{E(s)} ≥ √n(s) + u(s)ᵀδ/√n(s), with n = d₀ᵀE(s)d₀ (affine in s) and u = DᵀE(s)d₀.
- On [n_lo, n_hi] ∋ n(s), with n_lo > 0 checked: √n ≥ a_n + b_n·n. Any slope works. The line is checked below √ at both
  endpoints, with rounding toward a smaller a_n, so it holds on the whole interval by concavity.
- u(s)/√n(s) is enclosed by interval division.

## Combine (patch bound)
Φ ≤ [c₊ + c₋ − a_n − b_n·n](s) + Σ_iδ_i[b₊ + b₋ − u/√n]_i(s) + δᵀ(Q₊ + Q₋)δ + (lip₊ + lip₋)‖Dδ‖_E + extra₊ + extra₋.
- The s-affine part is bounded by its centre value plus Σ_k|coef_k|·h_k. h_k is the box half-width, rounded up.
- The δ-parts are bounded by magnitudes × σ (and σ²).
- Both sides share δ, because −d = −d₀ + (−D)δ.

**Acceptance.** A patch is accepted iff the bound is < 0. A box is certified iff every patch is accepted, within the patch
budget and σ ≥ minsig. Otherwise the driver splits the box at the midpoint of its widest coordinate, up to depth 3. This
was never needed: 0 splits.

## Interval arithmetic
- Every operation is computed in round-to-nearest and then widened by one nextafter step on each side. This encloses the
  exact result, including at binade boundaries and for subnormals.
- Doubles that are themselves the data enter as degenerate intervals: box centres, T, D, g, Lm, and multipliers.
- Every product with ∂E/∂s_k is an interval product. The only unwidened products are exact: ε-derivatives
  (∈ {0, −1}) ÷ 2, and 2θ.
- sqrt is IEEE correctly rounded, then one ulp outward.
- Fail-closed: squp(NaN) = +∞, idv returns (−∞, ∞) on a NaN quotient, magnitudes of NaN intervals are +∞, and combine
  returns +∞ for non-finite n, a_n, b_n or totals. A patch is accepted only if its bound is < 0.
- Builds: clang -O2 -ffp-contract=off (macOS arm64) and gcc -O2 -ffp-contract=off (Linux x86-64, SSE2). No fast-math.

## Validation
**Smoke test** (p7audit_smoke.py; tiny boxes, half-width 2⁻²⁴; r₀ = 0.38). Both certifiers agree:
- rejected: the family "9 unit edges + 1 short edge" at r = 0.38278 and 0.38296 (cell diameter > 1), and the exact
  falsifier (diameter = 1);
- certified: the family at r = 0.38305 and 0.38345;
- so r* = 0.3830014 is reproduced from both sides.

## Reviews
- Math: v1 had 3 GAPS (exact K, subnormal exactness, mask convention). After the fixes, v2 got NO GAPS (fresh reviewer, 02:15 UTC).
- Code: v1 had 3 BUGS (exact K, subdivision below ulp, NaN). After the fixes, v2 was judged CORRECT (fresh reviewer, 02:10 UTC).

Results: see audit_p7.md §4.
