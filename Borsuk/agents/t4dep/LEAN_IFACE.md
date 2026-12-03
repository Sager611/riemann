# B(r₁) for Lean (agent t4dep) — interface for a Lean agent

**Superseded 2026-12-03 05:28 UTC: done by t4dep itself — lean/LEAN.md (T4P.T4Rule_365, Settle4.borsuk4_iff_open_365).**

**Target.** \`Settle4.T4Rule (365/1000)\` (definition in agents/lean6/Route6.lean: compact K, diam K = 1, IsMinBall K c R,
r₄ ≤ R², ContactRep K c R 4 ⇒ Splits K). Today the route uses \`T4Rule_369\` (lean7/src/L7Final.lean); substituting
\`T4Rule (365/1000)\` gives Borsuk4 ⟺ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8).

**Mathematics.** BAND.md (statement, proof (a)–(f)) and ENGINE.md (bound, vertex reduction, patches); reviewed: review/R1, R2.

## Lemmas (suggested split)
1. **Relabel.** ContactRep is invariant under permuting the contacts; choose the labels with s₂₃ = max s_ab, s₀₂ = max of the side
   edges (s_ab = 1 − |p_a − p_b|²).
2. **Jung identity.** For w ∈ Δ₃ with Σ w_a p_a = o: Σ_{a<b} μ_aμ_b(1 − s_ab) = r − |Σ μ_a (p_a − o)|² for every μ ∈ Δ₃
   (lean6 already proves the special case used in Lemma S4). Hence g(s) = r, g convex, g non-increasing along rays, g ≤ F/4.
3. **Cone cover.** For canonical s: sort the five non-23 coordinates (02 last among side edges ⇒ one of the 30 orderings π);
   s = Σ_i t_i g_i with t_i ≥ 0 the successive differences of the sorted coordinates and g_i = Σ of the top i unit vectors (nested
   supports); g_i = (1+i) f_i; the cone-simplex vertices are v_i = ρ_i f_i (exact dyadics in cNN.in). With g(v_i) ≤ F(v_i)/4 < r₁
   (exact rational check) and convexity + monotonicity: s ∈ conv{0, v₀..v₅}, with explicit barycentric coordinates.
4. **Rule.** Cone π carries 5 sites (c_k ∈ ℚ³, β_k, b_k) (dyadic, cNN.in, \`sites 5\` lines: c0 c1 c2 β b colour);
   ℓ_k(x) = ⟨x − o, −Σ_j c_kj (p_{j+1} − p_1)⟩ + β_k ⟨x − o, n⟩ + b_k (labels 0..3, n oriented as in \`Settle4.orient\`);
   part k = {x : ∀ j, ℓ_j(x) ≤ ℓ_k(x)}; parts cover ℝ⁴ (argmax over a finite set).
5. **PDCell (per cone).** For all configurations in the cone-simplex and every k: diam(part_k ∩ B(o,√r) ∩ ⋂_a B(p_a,1) ∩ {⟨x−o,n⟩ ≤ ½}) < 1.
   This is lean6's T4Red generalised: (a) halfspaces L_c(γ) + m z + κ ≥ 0 with arbitrary c ∈ ℚ³ (lean6: c = unit vectors and
   z-bounds only); Gb becomes [wᵀEw − 2θ₀⟨w,ε⟩ + 4θ₀²r + ζ²]/(4Θ) + ⟨D,ε⟩/2 + θ₁ + Σθ_{j+2}(1−ε_j) + Σ μ_h κ_h with
   D = d + Σ μ_h c_h, w = D − 2θ₂₋₄, ζ = d_z + Σ μ_h m_h (lean6's r-form: F = 4r); (b) the 7 vertices are data (lean6: conv{0, D e_k});
   (c) direction patches exactly as T4Chk (multipliers μ(δ) = μ₀ + Mδ affine, θ constant; corner checks; Cauchy–Schwarz for N).
6. **Certificate run.** certOK(cone) by native_decide on the leaf data. Reference semantics: exact_check.py (rational arithmetic,
   independent of t4pd), which also checks the patch-tree tiling of every face (diameter pairs: the sg = +1 face of each axis).

## Data
- Inputs: aws/band0365/c00.in … c29.in (header \`ZT minsig maxpatch verbose\`, 7 vertex lines of hex defects s01 … s23, \`sites 5\`,
  5 site lines, \`-1\` = all same-colour pairs).
- Certificates (not stored, 16 MB each): \`T4PD_R1=0.365 T4PD_CERT=f t4pd cNN.in\`; lines
  \`L pa pb ax v0[4] σ depth\` + two lines \`C th θ[5] d0 d[3] dz nh H | μ₀ M[4] …\` (hex doubles = exact dyadics; first line the
  +direction candidate in piece pa, second the −direction candidate in piece pb). ~16.5k leaves per cone, 496,480 in total.
- Size: lean6's T4Cell_0369 (20,526 leaves, 2 cells, 7 vertices) took 30 min / 2.9 GB; B(0.365) is ~24× more leaves (5 cells per
  cone): one Lean file per cone (30 runs), or coarser leaves. lean6 rounded multipliers to 2⁻²⁸ before evaluation (smaller data); t4pd
  does not yet — add it if the data size matters (the worst exact margin is −8·10⁻⁸, so rounding may force local re-subdivision).
