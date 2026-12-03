DONE
2026-12-03 18:25 UTC (date -u)
Node: n = 4, Open4 bottom — does JOINT compatibility of near-diameter chords give the missing union bound? (brief chords4)

## Answer
Yes inside the near-rigid capture regime, and only there. Joint compatibility (all chords of one diameter-1 set = the constant-width
completion, a second-order law) PROVES a δ² law and moves UB(1)/PCF from r = 0.302 to 0.3042 (explicit margin to 0.3038). But the
balanced (near-rigid) capture step that every union bound in the project uses FAILS BY r_vf = (4 − √6)/5 ≈ 0.3101, and on the strongest
Open4 adversaries ≈ 30 % of bad cells at r ≥ 1/3 are bad only through the new vertex–facet chords. No sharper constant for the rigid
family reaches Open4's interior; a two-family capture analysis is required. All details: LAYER.md.

## Claims (status)
1. PROVED + 3 fresh reviews (PASS WITH FIXES, all applied: review_layer_1/2/3.md) + CERTIFIED (layer_bound.py, interval arithmetic).
   **Theorem L (layer theorem).** For X ⊂ B̄(0,R), diam X ≤ 1, R² = 3/10 + δ, 0 < δ ≤ 0.0042: E₁(X) ≤ 30 ε g(ρ₁/s₀)/(g₁ F(ρ₀)).
   Ingredients: (K) completion K ⊇ X, φ = h_K − 1/2 odd, C^{1,1}, |f″ + f| ≤ 1/2 on great circles (from the ½-Lipschitz midpoint map);
   (Lemma D) a capturing cell puts its rigid direction d* into {|φ| ≤ ε} (ε ≈ 3.6δ, exact identity for ⟨m,u⟩ in Lemma-C variables) and its
   midpoint into a cap of radius τ + Ω/2 around m_K(d*); (Lemma B) level sets of φ have two-sided balls of radius arctan(|∇φ|/(1/2+|s|))
   (Sturm comparison; sharp for the star's 30°-spheres); (Lemma T) hence area ≤ 2π²/F(ρ₀) (an off-sphere tube capacity); coarea.
   - **L1:** E₁ ≤ 0.9555 (asserted) for every compact set of diameter ≤ 1 in a ball of squared radius ≤ 0.3042: UB(1), PCF, and (L14) a
     uniform margin — Open3/Open4/Open5 below r = 0.3042 (before: 0.302, M1). Contact-free.
   - **L3 (explicit margin):** E_T ≤ 0.994218 (asserted) for T² = 0.999 at r ≤ 0.3038: five parts of diameter < √0.999 ≈ 0.99950
     (before: r ≤ 0.301, M1-T). Form consumed by FiniteMargin.
   - **L2 (δ² law):** E₁ ≤ 54,300 δ² for all 0 < δ ≤ 0.0042 (asserted; first-order M1 ≈ 470δ). C is ×150–200 above the observed sup.
2. PROVED (elementary) + reviewed (review_layer_3.md, PASS WITH FIXES applied). **Proposition VF.** For r ≥ r_vf = (4 − √6)/5 ≈ 0.310102
   a closed cell contains a unit chord from a vertex ray to the opposite facet-centroid ray with unbalanced sign vector (Σσ = ∓2), at
   direction distance ≈ 0.93 from every balanced rigid chord; Lemma C's sign argument then no longer justifies the 15-event cover of
   ub's M1, cap2's TL/Q2 local route and Theorem L. NUMERICAL converse (SLSQP): no longer unbalanced chord found (1.795757·R).
3. NUMERICAL. (a) capture_types.out: share of bad cells bad ONLY via unbalanced chords on crux3's exact Open4 adversaries: 0 % (0.3125),
   6 % (0.32), 32–33 % (1/3, 0.34), 32 % (0.35), 31 % (0.36), 30 % (0.365), 28 % (E₁ record 0.368). (b) vf_types.out: a hub (contact
   star) is captured ≈ 600δ^{5/2} at edges, plus ≈ 170(r − r_vf)² (facet side) and ≈ 2400(r − r_vf)³ (vertex side) above r_vf — 49 % of
   a hub's E₁ at 1/3. (c) struct_scan.out: Σ-sheets scale as δ² (coefficient 35–230), hub sheets as δ^{5/2}: Q2's δ² coefficient near
   3/10 comes from sheets where both chord endpoints move. (d) Falsification: Lemma D constants sharp to 8 % (SLSQP); 0 violations of
   the layer/cap conditions on the Σ-sphere (fals_0004.out).
4. HEURISTIC. The decoupled layer × cap product cannot pass r ≈ 0.307 even with the exact zero-set area (ceiling.out); on eikonal zero
   sets the sheet type is the curvature, A_T = −s·S_Z, so the remaining δ²-constant gap is a global sheet-type × area inequality (§11).

## Files (Borsuk/agents/chords4/)
LAYER.md (statement, proofs, tables, §9–§12 analysis); review_layer_1.md, review_layer_2.md, review_layer_3.md.
Certificates: layer_bound.py (+ iv.py, ub's interval class): `uv run --no-project --with mpmath python layer_bound.py 2 1000 3 1000 4 1000
42 10000 43 10000` (cert_rows.out), `… 42 10000 claim 9555 10000` (cert_0042_claim.out), `… T 999 1000 38 10000 claim 994218 1000000`
(cert_T999.out), `… delta2 42 10000` (delta2.out). check_identity.py (identity D3). Numerics: falsify_layer.py (fals_0004.out),
struct_exp.py / struct_scan.py (struct_scan.out), ceiling.py (ceiling.out), vf_check.py (vf_check.out), vf_types.py (vf_types.out),
capture_types.py (capture_types.out). vf_converse.py: attempted 8-dim certification of the converse of VF (see LAYER.md §12).

## Suggested lines
- LEDGER, row "r ≤ 0.301, any m": extend — "r ≤ 0.3042, any m: central fan, union bound E₁ ≤ 0.9555 (Theorem L; completion layer +
  off-sphere tube capacity); explicit margin T = √0.999 for r ≤ 0.3038 — proved, 3 reviews, interval certificate — agents/chords4/LAYER.md".
- LEDGER tools: "Theorem L / Lemmas B, T: φ = h_K − 1/2 of any constant-width completion satisfies |f″ + f| ≤ 1/2 on great circles; its
  level sets have two-sided balls of radius arctan(|∇φ|/(1/2+|s|)) and area ≤ 2π²/F(ρ₀)." "Proposition VF: r_vf = (4 − √6)/5."
- NOGO (method barrier, proved + numerical): "Union bounds on M1's Lemma C (15 balanced-pairing events: ub M1, cap2 TL/Q2, chords4
  Theorem L) — confined below r_vf = (4 − √6)/5 ≈ 0.3101 (vertex–facet unit chords; ≈ 30 % of bad cells of Open4 adversaries at r ≥ 1/3
  are bad only through them); the decoupled layer × cap estimate stalls near 0.307 even with exact areas — agents/chords4/LAYER.md §9,
  §12. Trigger: a two-family (edge–edge + vertex–facet) capture lemma with a joint (d*, m*) density."
- NOGO parked UB line: "… now proved to r = 0.3042 (chords4); Q2 (cap2) is a δ² mechanism only below 0.3101."
- TREE (P12/UB node): "UB(1) proved to 0.3042 (explicit margin 0.3038), δ² law proved (C ≤ 54,300); rigid capture ends by 0.3101;
  Open4 interior needs the vertex–facet family — agents/chords4/."
