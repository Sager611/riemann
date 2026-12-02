DONE
2026-12-02 20:53 UTC (date -u)

Node: n = 4, rigorous union bound (UB) for central simplex fans, contact-free; owner of UB for the whole Open3 row
(orchestrator review 2013). Summary: M1 PROVED (explicit δ and explicit uniform margin); M2 NOT proved — local union bounds
cannot reach r = 1/3 (quantified), a global "capacity" inequality is needed (route and missing lemma stated).

## Claims
1. PROVED — Theorem M1 (M1.md; fresh reviewer ≈19:50 UTC: PASS WITH FIXES, fixes applied; reviewer's independent
   integer-arithmetic re-check E_1 ≤ 0.995662): r = 3/10 + δ, δ ≤ 1/500, every compact X ⊂ B̄(0,√r) with diam X ≤ 1 has
   E_1(X) ≤ 0.9957 < 1 (Haar-random central regular-simplex fan, apex = ball centre). δ ≤ 0.0024 if the spherical
   isodiametric inequality is cited (Remark 2; reference not yet confirmed).
2. PROVED — Theorem M1-T (same review; re-check E_T ≤ 0.685676): r ≤ 0.301 ⇒ E_T(X) ≤ 0.686 with T = √0.999 = 0.9994998…;
   hence every compact admissible set (any contact type) with r ≤ 0.301 splits into 5 parts of diameter < T by one central
   simplex fan. Explicit uniform margin 1 − T ≈ 5·10⁻⁴ on Open3, Open4, Open5 ∩ {r ≤ 0.301}; replaces the non-explicit
   δ, T₀ of Theorem E (open3b ROW.md §2). Certificate: m1_bound.py + iv.py (outward-rounded interval branch and bound).
3. PROVED tools (reusable, MACHINERY.md §1): Lemma M (diametral-chord midpoints are 1/2-Lipschitz in the chord vector);
   cell lemma (a chord of length ℓ in one cell has midpoint ≥ ℓ/√20 from the apex); slack identity
   4|m|² − ℓ²/5 = |p°|² + s·t + (4/5)q̄²; Lemma K (condition Haar on the image of the rigid chord direction: the union over
   the whole chord family collapses to one cap of a 2-sphere); Lemma S (120° normalisation: capture at θ ≥ 120° ⇒ capture
   of the symmetric 120° sub-pair); wedge form of capture (all four facet normals in a 60° wedge); axis-profile identity
   E_1 = (5/2π²)∫_{S³} π_X(a) da.
4. NUMERICAL — Lemma C is sharp (SLSQP attains the certified suprema, mc_lemmaC.py); contact star: star part
   q*(120°) = 0.204 ± 0.003, Σ part 0.202 ± 0.003 (star_sigma.py, 20,000 fans, exact per-fan tests), always different
   cells, so E_1 = 0.405; Lenz arcs (complete bipartite diameter graphs, r(β) = 1/2 − cos²(β/2)/4): E_1 ≈ 0.016 at
   r = 1/3, 0.17 at 3/8 (weak); adversarial ubfree_r0.3333 (702 pts): E_0.999 ≈ 0.27 carried by ~10 interior hubs at
   radius ≈ 0.565 (partial stars).
5. NEGATIVE (method barrier, quantified, MACHINERY.md §3): at r = 1/3 Lemma K gives ≥ 2.1 already for the single Σ-family
   (truth 0.2027); coverings by Lemma-K pieces cost ∝ h⁻³; Fubini/Markov loses ≈ 470×; Kac–Rice counts need curvature
   derivatives. Any proof of M2 must use global structure (how many stars/Σ-spheres a diameter-1 set holds), not
   pairwise Lipschitz control.
6. BARRIER (MACHINERY.md §7): the Hopf chord field m(u) = (R/2)·iu (R² = 1/3) satisfies Lemma M and all single-chord
   constraints yet has E₁ ≥ 4.98 (hopf_E.py, numerical): Lemma-M methods (Lemma K, fibre counts) cannot prove UB(1) at 1/3.
   Lemma G (PROVED): |⟨m_u − m_v, u + v⟩| ≤ |u − v|²/4 − |m_u − m_v|²; it forces m = φu + ∇_Sφ (gradient structure) and
   kills the Hopf field; any M2 proof must use it.
7. CONJECTURE (MACHINERY.md §5–6): at r ≤ 1/3, E_1(X) ≤ 2q*(120°) + o(1) ≈ 0.41. Reduction: UB(1) ⟺ ∫π_X < 2π²/5 = 3.95;
   missing global lemma ∫ min(1, c·N_a) da < 3.95 (N_a = patch-scale covering number of the fibre of chord directions
   whose midpoint direction is ≈ a). Fat fibres need nearly full Σ-spheres; two nearly full Σ-spheres are incompatible.

## Predictions (written before runs)
- P-M1 (19:26): δ₁ ∈ [0.0015, 0.003] — HOLDS (0.002 / 0.0024).
- P-M2 (20:40): no rigorous M2 without a global capacity inequality; max E stays ≈ 0.41 — HOLDS (none found; Lenz 0.016).

## Files (Borsuk/agents/ub/)
M1.md (theorems + proofs), m1_bound.py + iv.py (certificate; `python3 m1_bound.py`, `... headline`), out_table.txt,
out_headline.txt, mc_lemmaC.py (sharpness), MACHINERY.md (tools, r = 1/3 structure, barrier, axis profile, conjecture),
star_sigma.py, lenz_E.py, anat.py, hopf_E.py (numerics).

## Suggested lines
- LEDGER: new row "any m, r ≤ 0.301 | central simplex fan, Haar union bound (Lemma K) | proved, reviewed, interval
  certificate; margin T = √0.999 | agents/ub/M1.md | — | ub". Open3/Open4/Open5 open ranges start at r > 0.301.
- TREE P12: "UB(1) proved for r ≤ 0.302 with explicit uniform margin on r ≤ 0.301 (ub, M1); local union bounds barred at
  r = 1/3 (MACHINERY §3); M2 needs a global capacity inequality (conjecture E ≤ 0.41)".
- NOGO (Proved, method class): "Local union bounds for central fans — Lemma-M conditioning, Lemma-K coverings, Fubini/Markov
  — cannot prove UB(1) at r = 1/3 (Σ-sphere alone bounded by ≥ 2.1; covering cost ∝ h⁻³) — agents/ub/MACHINERY.md §3".
  Parked trigger: a global inequality bounding the number of independent stars/Σ-spheres.
