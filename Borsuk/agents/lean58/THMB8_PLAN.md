# lean58 — Theorem B(8) plan (2026-12-04 14:20 UTC)

Done: LNB8Phi (Lemma Φ(8): outside B* by bbo8 native_decide, inside B* by face certificates via linarith),
LNB8A (thmA8: |λ−μ|² ≤ 2 on P×P, equality ⇒ critical pair).

Remaining (n = 8 geometry):
1. LNBary (general n): pt v λ = Σ λ_i v_i; 2 dist(pt λ, pt μ)² = Σ(λ−μ)² (Σλ = Σμ = 1); 2 dist(pt λ, v_j)² = Σλ² − 2λ_j + 1;
   exists_pt, pt_inj; InCell j x ⇒ InP n (λ ∘ swap 0 j).
2. LNB8G1: crit S (1/3 on S, −1/6 off S), X S = pt v (crit S); Σ crit S = 1 iff |S| = 5; 2 dist(X S, X S')² = (10 − 2|S∩S'|)/4;
   X S ∈ cell j ⟺ j ∈ S; Theorem A(8) geometric for cell j: dist ≤ 1, = 1 ⇒ X S, X T with S ∩ T = {j}.
3. LNB8G2: Lemma B. Local (elementary, no matrix inverse): with Δ = λ − crit T, A = S{j}, B = Sᶜ, P = Σ_A Δ, Q = Σ_B Δ:
   sphere at m ∈ A ⇒ Δ_m ≥ −P/2; cell at m ∈ B ⇒ Δ_m ≤ Δ_j; hence P ≥ 0, 5Q ≤ −4P, ‖Δ‖₁ ≤ 26(P − Q), and
   Σ(λ − crit S)² = 2 − (P − Q) + |Δ|² ≤ 2 − ‖Δ‖₁/52 for ‖Δ‖₁ ≤ 1/52. Far: compactness + thmA8 equality.
4. LNB8G3: run-end rule f, partition A_j / F_j with radius r (finite min), cases (i)–(iv), compact ⇒ diam < 1; reg8.
Stop trigger: if step 3 is not compiled by 2026-12-05 12:00 UTC, ship n = 8 with RegSplit 8 as a named hypothesis.
