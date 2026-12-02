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
Non-topological: w⁵ = 0 for P29 and w⁶ = 0 for P37, P41 on Hom(K₂, ·) (code/sw_index.py), so Lemma T is silent in every candidate dimension (ℝ⁵–ℝ⁷).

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
| (29, 5) | infeasible, κ = 0.0766 | CERTIFIED, κ = 95112/1379405 (two verifiers) | out/p29_symcert_R5.json.gz, out/p29_verify_R5.log |
| (29, 6) | feasible, κ = −0.0016 | — (no certificate exists at level 2) | aws/sym_p29_d6.out |
| (37, 6) | infeasible, κ = 0.167 (Γ-reduced) | CERTIFIED, κ = 763371/5085200 (both verifiers) | out/p37_symcert_R6.json.gz, out/p37_verify_R6.log |
| (37, 7) | feasible, κ = −0.0021 (Z_q: −0.0023) | — | aws/gam_p37_d7.out, aws/sym_p37_d7.out |
| (41, 6) | infeasible, κ = 0.164 | CERTIFIED, κ = 46953/319018 (both verifiers) | out/p41_symcert_R6.json.gz, out/p41_verify_R6.log |
| (41, 7) | feasible, κ = −0.0027 | — | aws/gam_p41_d7.out |
| (53, 7) | infeasible, κ = 0.205 | CERTIFIED, κ = 160927/874030 (both verifiers; 1,026,028 monomials checked) | out/p53_symcert_R7.json.gz, out/p53_verify_R7.log |
| (61, 7) | infeasible, κ = 0.459 (tuned Clarabel) | CERTIFIED, κ = 1908198/4614635 (both verifiers; 1,790,778 monomials) | out/p61_symcert_R7.json.gz, out/p61_verify_R7.log |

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

## Review
Fresh reviewer a2a72b18 (statement, proof shape and full verifier source inline): COMPLETE for (29,5), (37,6), (41,6), (53,7)
— Gram-pairing positivity of the S/A terms over the (i, δ) pair parametrisation, Fourier-block PSD criterion, real
embedding and interval LDL, the W block with the constant row (congruence by diag(1, q^(−1/2))), full-expansion identity
including translates and multipliers, legitimacy of the centring multiplier; it re-checked the four certificates'
structure (symmetries, supports, difference classes) exactly. Its remark that the verifier did not itself assert these
structural prerequisites is fixed: circ_sos_verify.py now asserts index ranges, z(a,b,τ) = z(b,a,−τ), Zf symmetry and
shapes; re-run on all four certificates: CERTIFIED (aws/reverify_*.out).

## Realisation numerics (prediction P21: r(P_q) ≥ χ(P_q) − 1 in every tested counterexample dimension)
Any graph is a diameter subgraph in ℝ^(χ−1) (collapse colour classes onto a regular simplex), so r(P_q) ≤ χ − 1 and a
counterexample needs r ≤ χ − 2. Penalty minimisation (code/p17_real.py, coincidences allowed; best over all starts):
P29/ℝ⁶ 0.8821 (≥ 1,600 starts), P37/ℝ⁷ 4.08 (1,643), P41/ℝ⁷ 2.00 (2,013), P37/ℝ⁸ 0.829 (2,592), P53/ℝ⁹ 2.64 (2,127),
P61/ℝ¹¹ 0.902 (1,611); realised instantly: P29/ℝ⁷, P37/ℝ⁹ (= χ − 1). P21 holds on every pair tested.

## Consequences for the hedge
- **Theorem Q** (exact, computer-assisted, two independent verifiers each; reviewer a2a72b18 COMPLETE for the first four,
  same verifier with structural assertions for P61): Paley(29) ∉ ℝ⁵, Paley(37) ∉ ℝ⁶, Paley(41) ∉ ℝ⁶, Paley(53) ∉ ℝ⁷,
  Paley(61) ∉ ℝ⁷ (as diameter subgraphs, coincidences allowed). With Theorem P: Paley(17) ∉ ℝ⁴. n = 8 extra: Paley(73)
  (χ = 15) ∉ ℝ⁸ — CERTIFIED by both verifiers (κ = 731187/1698934; 3,651,753 monomials; out/p73_symcert_R8.json.gz).
- Novelty: scouts af099258 (Paley realisation dimension, SOS non-realisability): nothing found; Musin (arXiv:2511.03668)
  treats two-distance embeddings, not minimum diameter-graph dimension.
- The quadratic-residue counting mechanism survives level 2 only at (29, 6), (37, 7), (41, 7) — the three explicit open targets
  (all χ ≥ d + 2, all non-topological in the tested sense, all numerically far from realisable: best penalties 0.882 for
  P29/ℝ⁶ (792 + AWS starts), 4.08 for P37/ℝ⁷ (1,643 starts)).
- Rank screen (Lemma R, code/iota.py): ι(P29) = 5, ι(P37) = 7, ι(P41) = 6 — the survivors pass it too.
- Level-2 barrier (exact statement): for these three pairs no degree-4 certificate of this shape exists (the relaxation is
  feasible), so excluding them needs degree ≥ 6 (level 3) or a non-SOS argument.

## Same mechanism, α ≤ 3 circulants in ℝ⁶ (the 9 classes surviving Λ′; window N ≤ 39 complete)
| graph | N | ϑ(H̄) | level 2 in ℝ⁶ | exact | numerics |
|---|---|---|---|---|---|
| C23a = ±{1,2,3,4,6,10} | 23 | 6.028 | infeasible κ = 0.015 | CERTIFIED κ = 55458/4119365 (both verifiers) | — |
| C23b = ±{1,2,3,4,8,11} | 23 | 5.835 | feasible κ = −0.0011 | — | best penalty 1.428 (10,288 starts) |
| C23c = ±{1,2,3,5,6,8} | 23 | 6.241 | infeasible κ = 0.010 | CERTIFIED κ = 2997/320539 | — |
| C25 = ±{1,2,3,4,6,10,12} | 25 | 6.365 | infeasible κ = 0.080 | CERTIFIED κ = 391617/5465240 | — |
| C22_0 = ±{1,2,3,4,6,10} | 22 | 6.013 | infeasible κ = 0.0070 (as predicted) | CERTIFIED κ = 19437/3076690 | — |
| C22_1 = ±{1,2,3,4,6,10,11} | 22 | 6.241 | infeasible κ = 0.0071 (as predicted) | CERTIFIED κ = 2187/341938 | — |
| C22_2 = ±{1,2,3,4,7,11} | 22 | 5.608 | feasible κ = −0.0009 (as predicted) | — | best penalty 0.7257 (2,748 starts) |
| C22_3 = ±{1,2,3,4,10,11} | 22 | 5.917 | INFEASIBLE κ = 0.0040 — P22 prediction FAILED (ϑ̄ < 6) | CERTIFIED κ = 119/33010 | — |
| C22_4 = ±{1,2,3,5,10,11} | 22 | 5.182 | feasible κ = −0.0010 (as predicted) | — | best penalty 0.7257 (931 starts) |
Certificates: out/c23a|c23c|c25|c22_0|c22_1|c22_3_symcert_R6.json.gz (+ verify logs). Even q is handled by doubling the
δ = q/2 pairs and adding the identification G_(i,q/2) = G_(i+q/2,q/2) to the ideal (multiplier 'nu'); the independent
verifier identifies them through unordered vertex-pair keys, so it checks the identity in the true ring (validated on
K₄/ℝ², K₆/ℝ⁴, Cay(ℤ₈, ±{1,2,4})/ℝ² certified; K₄/ℝ³, K₆/ℝ⁵, octahedron/ℝ² refused).
So of the 9 classes, 6 are excluded exactly; C22_2, C22_4, C23b are level-2 feasible (survivors).
Review of the even-q extension: fresh reviewer 528d3a28 COMPLETE (Fourier criterion on the doubled labelled space incl. the
real mode q/2, Gram pairings with repeated/negated tensors, identity in the genuine Gram entries, the class q/2).

## Empirical ϑ-law (prediction P22: 4 of 5 N = 22 predictions right)
Direction 'ϑ(H̄) > d ⇒ level 2 excludes' held on every pseudo-random circulant tested (Paley P13–P73, Γ₁₉, C23a, C23c, C25,
C22_0, C22_1); the converse FAILS (C22_3: ϑ̄ = 5.917 < 6, yet excluded from ℝ⁶). Before C22_3 the law read: level-2 SOS excludes H from ℝ^d iff
ϑ(H̄) > d — one dimension sharper than Lemma V+ (ϑ(H̄) ≤ d + 1). Not a theorem and false in general: C₅/ℝ² (ϑ̄ = √5 > 2)
and K_{d+1}/ℝ^d (ϑ̄ = d + 1) are realisable. So within the counting mechanism the level-2 survivors in dimension d are
exactly the pseudo-random candidates with ϑ(H̄) ≤ d (P29/ℝ⁶, P37/ℝ⁷, P41/ℝ⁷, C23b/ℝ⁶, …); those need degree ≥ 6.
