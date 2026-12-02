# Hedge n = 5–7: the quadratic-residue (Paley) counting mechanism (orchestrator review 0820)

## Mechanism
P_q = Cay(ℤ_q, QR), q ≡ 1 (mod 4) prime: α(P_q) ≪ ϑ(P_q) = √q. Lemma V+ (vector colouring) admits P_q in ℝ^d iff
d + 1 ≥ √q, while χ(P_q) ≥ q/α(P_q). So P_q is the natural non-topological counting candidate: it passes every spectral
test exactly when √q ≤ d + 1 and is a Borsuk counterexample in ℝ^d iff it is a diameter subgraph there and χ ≥ d + 2.

| q | α | χ (SAT) | ϑ = √q | Λ′ passes in | candidate pairs (χ ≥ d+2, d+1 ≥ √q, n ≤ 7) |
|---|---|---|---|---|---|
| 29 | 4 | 8 | 5.39 | ℝ⁵, ℝ⁶, ℝ⁷ | d = 5, 6 |
| 37 | 4 | 10 | 6.08 | ℝ⁶, ℝ⁷ | d = 6, 7 |
| 41 | 5 | 9 | 6.40 | ℝ⁶, ℝ⁷ | d = 6, 7 |
| 53 | 5 | 11 | 7.28 | ℝ⁷ | d = 7 |
| 61 | 5 | 13 | 7.81 | ℝ⁷ | d = 7 |
Non-topological: P29 has w⁵ = w⁶ = 0 on Hom(K₂, P29) (code/sw_index.py), so Lemma T is silent in ℝ⁵, ℝ⁶.

## Prediction P20 (written 08:30 UTC, before any SOS run on these graphs)
Level 2 gains about one dimension over ϑ (as for P17): infeasible at d₀ = ⌈√q⌉ − 1 — (29,5), (37,6), (41,6), (53,7), (61,7) —
feasible at d₀ + 1 — (29,6), (37,7), (41,7).

## Tool: Z_q-symmetric level-2 SOS (code/circ_sos_sym.py → circ_sos_cert.py → circ_sos_verify.py)
Centred gauge (Σ x_i = 0), translation-invariant certificate: orbit coefficients for the S-terms (traceless symmetric
tensors, the only d-dependent terms), A-terms (bivectors), non-edge localisers (1 − D_f)(λ_f + ⟨Z_f, G⟩), the quadratic form
W on (1, G) and multipliers for the edge equations and the centring; ZS, ZA, W block-diagonal in Fourier modes t (blocks of
size ≤ (q+3)/2). circ_sos_cert.py rounds the orbit data to rationals, defines W by the coefficient identity (so it holds
exactly) and checks PSD of all Fourier blocks rigorously (t = 0 exactly; t ≥ 1 in python-flint ball arithmetic, 256 bits);
circ_sos_verify.py independently expands the full identity in all Gram entries (no orbit bookkeeping) and re-checks PSD in
mpmath interval arithmetic. Validated: certifies K₅/ℝ³, Cay(ℤ₇, ±{1,2})/ℝ², P17/ℝ⁴ (second proof of Theorem P), Γ₁₉/ℝ⁵
(second proof of Theorem Γ); refuses K₅/ℝ⁴, C₅/ℝ², C₇/ℝ², Cay(ℤ₇, ±{1,2})/ℝ³, P13/ℝ⁴, P17/ℝ⁵.

## Results
| pair | level 2 (Clarabel, κ) | exact | files |
|---|---|---|---|
| (29, 5) | infeasible, κ = 0.0766 | CERTIFIED, κ = 95112/1379405 (two verifiers) | out/p29_symcert_R5.json, out/p29_verify_R5.log |
| (29, 6) | feasible, κ = −0.0016 | — (no certificate exists at level 2) | aws/sym_p29_d6.out |
| (37, 6) | infeasible, κ = 0.167 (Γ-reduced) | CERTIFIED, κ = 763371/5085200 (both verifiers) | out/p37_symcert_R6.json, out/p37_verify_R6.log |
| (37, 7) | feasible, κ = −0.0021 (Z_q: −0.0023) | — | aws/gam_p37_d7.out, aws/sym_p37_d7.out |
| (41, 6) | infeasible, κ = 0.164 | CERTIFIED, κ = 46953/319018 (both verifiers) | out/p41_symcert_R6.json, out/p41_verify_R6.log |
| (41, 7) | feasible, κ = −0.0027 | — | aws/gam_p41_d7.out |
| (53, 7) | infeasible, κ = 0.205 | CERTIFIED, κ = 160927/874030 (both verifiers; 1,026,028 monomials checked) | out/p53_symcert_R7.json, out/p53_verify_R7.log |
| (61, 7) | Clarabel failed; re-solving (SCS, tuned Clarabel) | — | aws/gam_p61_d7_*.out |

Γ-reduced solver (code/circ_sos_gamma.py): Γ = ℤ_q ⋊ ⟨g⟩ (g generates the squares); variables identified along x ↦ gx and the
transpose (bivector block with orientation signs), one equation per orbit, PSD only on the Fourier blocks t ∈ {0, 1, n0}
(the others are unitarily equivalent). P17/ℝ⁴: 477 variables instead of ~6,000; P61: 5,008. Output is expanded to the
ℤ_q layout, so circ_sos_cert.py / circ_sos_verify.py certify it unchanged (validated on P17/ℝ⁴: both verifiers CERTIFIED).

Realisation numerics (code/p17_real.py, coincidences allowed): P29 in ℝ⁷ is realisable (penalty 1e−15 at the first start;
χ = 8 = 7 + 1, so no counterexample); P29 in ℝ⁶: best 0.8821 over 792 starts (all strategies) — numerically NOT realisable,
but no level-2 certificate exists.

## Pattern (prediction P20 confirmed on every pair tested)
Level 2 excludes P_q from ℝ^d exactly when d < √q = ϑ(P̄_q) (P13/ℝ³, P17/ℝ⁴, P29/ℝ⁵, P37/ℝ⁶, P41/ℝ⁶, P53/ℝ⁷ excluded;
P13/ℝ⁴, P17/ℝ⁵, P29/ℝ⁶, P37/ℝ⁷, P41/ℝ⁷ feasible) — one dimension better than Lemma V+ (d + 1 < ϑ). Not a general law: C₅ = P5
(√5 > 2) is a diameter graph in ℝ² (pentagram) and K_{d+1} (ϑ = d + 1) in ℝ^d.

## Consequences for the hedge
- Exact (computer-assisted, two independent verifiers each): Paley(29) ∉ ℝ⁵, Paley(37) ∉ ℝ⁶, Paley(41) ∉ ℝ⁶, Paley(53) ∉ ℝ⁷
  (as diameter subgraphs, coincidences allowed). With Theorem P: Paley(17) ∉ ℝ⁴.
- The quadratic-residue counting mechanism survives level 2 only at (29, 6), (37, 7), (41, 7) — the three explicit open targets
  (all χ ≥ d + 2, all non-topological in the tested sense, all numerically far from realisable: best penalties 0.882 for
  P29/ℝ⁶ (792 + AWS starts), 4.08 for P37/ℝ⁷ (1,643 starts)).
- Level-2 barrier (exact statement): for these three pairs no degree-4 certificate of this shape exists (the relaxation is
  feasible), so excluding them needs degree ≥ 6 (level 3) or a non-SOS argument.
