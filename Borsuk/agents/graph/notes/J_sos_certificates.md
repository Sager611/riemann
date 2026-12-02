# Level-2 SOS (Lasserre) certificates for diameter subgraphs — tool and exclusions (2026-12-02)

## Tool (Lemma SOS; soundness reviewed for Theorem P, notes/I_paley17.md)
H a graph on {0, …, N−1}, d ≥ 1. A *realisation* is any map x : V → ℝ^d with |x_a − x_b| = 1 on edges and ≤ 1 on non-edges
(coincidences allowed); "H is a diameter subgraph in ℝ^d" iff one exists. Put x₀ = 0, G = Gram(x₁, …, x_{N−1}); the edge
equations are affine in G, so G = G(φ) = G₀ + Σ φ_t G_t (exact rref). For symmetric T, antisymmetric A, PSD Z_f, λ_f ≥ 0:
σ_T = tr(TGTG) − tr(TG)²/d ≥ 0, α_A = −tr(AGAG) ≥ 0, (1 − D_f)(λ_f + ⟨Z_f, G⟩) ≥ 0 on realisations. A certificate is such
data with Φ := Σ σ + Σ α + Σ_f (…) = φ̃ᵀMφ̃ and −M − κE₀₀ ⪰ 0, κ > 0 (exact LDLᵀ) — then no realisation exists.
Pipeline: code/sos_dual.py (Clarabel, ≤ ~170 Gram entries) or code/sos_dual_scs.py (SCS, memory-lean: 0.27 GB for P₁₇
instead of 7 GB) → code/sos_round.py (exact rounding, exact check) → code/sos_verify.py (independent exact verifier;
identical to the reviewed code/p17_verify.py except that the graph is read from the certificate's edge list).
Graph specs: code/graphspec.py ('circ:N:S', 'g6:…', 'json:PATH:LINE').

## Results (all certified: exact rational certificates, two independent exact programs)
| graph | d | κ | certificate | verifier log |
|---|---|---|---|---|
| Paley(17) = Cay(ℤ₁₇, ±{1,2,4,8}) | 4 | 7/2000 | out/p17_cert_R4.json | out/p17_verify_R4.log |
| (4,4,16)-graph #0 (= P₁₇ − v) | 4 | 3/5000 | out/r44_0_cert_R4.json | out/r44_0_verify_R4.log |
| (4,4,16)-graph #1 (McKay's r44_16.g6, line 2) | 4 | 1/1250 | out/r44_1_cert_R4.json | out/r44_1_verify_R4.log |
| Γ₁₉ = Cay(ℤ₁₉, ±{1,2,3,5,7}) | 5 | 29/100000 | out/g19_cert_R5.json | out/g19_verify_R5.log |
Graphs: out/r44_16.jsonl (both (4,4,16)-graphs; source McKay's Ramsey data r44_16.g6). Relaxation feasible (no
certificate possible) for: P₁₇ in ℝ⁵, K₅ in ℝ⁴, C₅/C₇ star polygons in ℝ², Cay(ℤ₇, ±{1,2}) in ℝ³, Cay(ℤ₉, ±{1,2,4}) in ℝ³.

## Theorem Γ (PROVED, computer-assisted; fresh reviewer 8fee4aa6 COMPLETE ~08:05 UTC: re-ran all three verifiers, checked graph identities, d = 5 handling and the logic; novelty scout 7d741878: no published result located)
Γ₁₉ is not a diameter subgraph in ℝ⁵ (no map ℤ₁₉ → ℝ⁵ with unit edges, non-edges ≤ 1). Γ₁₉ was the unique circulant
counting candidate in ℝ⁵ inside the Theorem W window and the only graph of the review-0420 deliverable that survived every
exact screen (notes/H_three_graphs.md). Hence: **no circulant Borsuk counterexample of counting type exists in ℝ⁴ or ℝ⁵**
(diameter graph Cay(ℤ_N, ±S) with α ≤ 3 and N > 3(d + 1)) — the window theorem W bounds N, circ_screen.py lists the
candidates (P₁₇; Γ₁₉), Theorems P and Γ exclude them.

## Corollary K4F (PROVED, computer-assisted, given the cited enumeration of (4,4)-graphs; reviewer 8fee4aa6 COMPLETE)
Every set X ⊂ ℝ⁴ of diameter 1 whose diameter graph G has α(G) ≤ 3 and ω(G) ≤ 3 has |X| ≤ 15.
Proof. If |X| ≥ 16 take Y ⊂ X, |Y| = 16. G[Y] has α ≤ 3 < 16, so diam Y = 1 and G[Y] is the diameter graph of Y; it is a
(4,4)-graph on 16 vertices, hence isomorphic to one of the two such graphs (McKay–Radziszowski enumeration of (4,4)-graphs,
data r44_16.g6: exactly 2 graphs; R(4,4) = 18), both excluded above (even as diameter subgraphs). ∎
So a counting-type Borsuk counterexample in ℝ⁴ (α ≤ 3, ≥ 16 points) must contain a regular unit tetrahedron (ω ∈ {4, 5});
with Theorem W: 16 ≤ |X| ≤ 24. In ℝ⁵ the K₄-free counting case is empty already by Ramsey (R(4,4) = 18 < 19).

## Running
SCS level-2 duals for the 9 surviving d = 6 circulant classes (ℝ⁶; aws/scs_d6_0..8).
