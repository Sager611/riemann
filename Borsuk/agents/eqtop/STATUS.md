DONE
2026-12-02 15:31 UTC

## Answer
OpenAI #156's 11th part is an *equality-case* argument. Axiomatised as a graded spectral structure (GSS) of shape
(0, n₂, …, n_k), it needs index tightness d + 1 = Σ(n_j + 1) and yields explicit support-complex predicates (Theorem E).
Budget: for n₂ > 0, depth ≥ 4 needs d ≥ 9 (first case (0,1,2,3), the shape of ℝP³ ⊂ ℝ⁹, whose predicates are UNSAT:
OpenAI Thm 6.5, DRAT-verified); an index-tight depth-3 shape with n₂ = a > 0 is exactly (0, a, 2a) (Theorem P). Hence
**in ℝ⁵–ℝ⁸ an index-tight GSS has the shape of a sphere (0, d−1), of a simplex (all zeros), of ℝP² (d = 5) or of ℂP²
(d = 8)**; Theorem E's predicates are satisfiable there (forced complexes ∂Δ, discrete, ℝP²₆, ℂP²₉), and wherever F2 applies
(n_k ≥ 1) the standalone degree condition g_*[X]₂ = Σ facets holds (degree-one collapse for spheres; for the ℝP²/ℂP² shapes
because partner spheres of partners meet transversally, u² ≠ 0). So OpenAI's
contradiction has no analogue in ℝ⁵–ℝ⁸: Q7 extends from index bounds to this equality-case route. Not covered: arguments
coupling one admissible map on X and on the partner sets beyond Theorem E's predicates. The two topological templates
(orientable (0,1,2) in ℝ⁵; (0,2,4) with v₂ = 0 in ℝ⁸) cannot occur. These predicates and the standalone degree condition
cannot certify a counterexample for d ≤ 8; whether one exists is not decided.

## Claims
| claim | status | file |
|---|---|---|
| GSS axioms G1–G7; verified for Sym_k(ℝ) projector sets via OpenAI §3–4 (σ = OpenAI's (3.1) measures); Herm_k(ℂ), Herm_k(ℍ), spin factors plausible, not re-checked. Theorem E: predicates F0–F3 (facet size n_k+1, mod-2 facet cycle = f_*[X], hereditary complements), C (k ≥ 3), T3 (if every three points have a common partner) | proved (OpenAI's proofs under G1–G7; 2 review rounds) | schema.md §2–3 |
| Lemma 2: shapes are all-zero or 1 ≤ n₂ < n₃ < … with n_j ≤ 2n_{j−1}; for n₂ > 0 depth ≥ 4 needs d ≥ 9 | proved (reviewed) | schema.md §4 |
| Lemma S (partner sets are spheres), Lemma C (strict excess: β = −⟨dτ·,·⟩ positive definite on partner spheres, since −dτ_w, −dτ_{τw} are PSD with product id) | proved (4 review rounds) | thmP.md |
| Theorem P (n₂ = a ≥ 1, index-tight, depth 3): partner sets of partners meet transversally; shape (0, a, 2a); u = PD[R(x)] has u² ≠ 0; a odd ≥ 3 impossible (Euler class); even a only 2, 4, 8 [Adams, literature] | proved (same reviews) | thmP.md |
| Theorem O: (0,1,2)-surface in ℝ⁵ is non-orientable (independent proof) | proved (NO GAPS) | thmO.md |
| Census: SAT for every admissible shape with d ≤ 8; SAT is robust to the encoder's extra predicates (N, T3/T4 where only dimension-allowed). Non-admissible shapes (m ≤ 9, encoder counts only; C omitted where Lemma 2(iii) fails although derived) are excluded by Lemma 2 | certified (models re-checked; encoder reviewed) | shapes_sat.py, out/census*.jsonl |
| (0,1,2,3) UNSAT under F0–F3, C, T3 without N: DRAT 19.9 MB, drat-trim VERIFIED; = OpenAI Thm 6.5 since T3 holds for ℝP³ (for other (0,1,2,3)-GSS T3 needs the common-triple property) | certified | out/s0123_Tn.jsonl; out/cnf/ regenerable |
| Forced complexes (derived rules F0–F3 + C): (0,1,2) → ℝP²₆ only (12 labelings, Aut 60); (0,2,4) → ℂP²₉ only (6720, Aut 54); (0,2,3) → K₈ (moot) | certified | enum_topo.py |
| ℝP²₆ ≅ ℝP² (closed surface, H₁ = ℤ/2); ℂP²₉ closed simply connected PL 4-manifold, H_* = ℤ,0,ℤ,0,ℤ (vertex links → ∂Δ⁴ by replayed bistellar moves), hence ≃ ℂP² [Whitehead–Milnor, classical] | certified + classical | manifold_check.py, out/manifold_*.json |
| Barrier Q7-E (d ≤ 8): shapes as above; predicates satisfiable; standalone degree condition holds wherever F2 applies (n_k ≥ 1); OpenAI's contradiction has no analogue. Joint realisability of F3's restrictions by one map not claimed | proved (from the rows above) | schema.md §8 |
| (0,1,2,4) [d = 10] SAT; (0,2,3,4) [d = 12] UNSAT with N and T3 imposed (CaDiCaL, no DRAT). Prediction written before the AWS run ("(0,1,2,4) SAT, (0,2,3,4) the only UNSAT candidate") held | SAT certified; UNSAT solver-only, conditional on encoder predicates | aws/hs_*.jsonl |
| Item 3: ℤ₂-equivariantly monotone invariants of M(X) (index, coindex, SW height; Fadell–Husseini: Index(S^d) ⊆ Index(M(X))) give colouring bounds ≤ d + 1 | proved (one line from Lemma T) | schema.md §9 |
| Item 3: ℤ_p (odd p) K_p-measure-complex index: no cap known (barycentres give (p−1)(d+1) − 1); the 9-dimensional ℤ₃ parameter space of 3-coloured spectral decompositions of ℝP³ (not a sphere) does not establish 11 | open | schema.md §9 |
Compact bridge: all results are for compact C^∞ sets (GSS); no finite-set result is claimed, so no bridge is needed.

## Reviews (fresh reviewer subagents, 2026-12-02)
- schema.md §2–4 + encoder: round 1 (3 reviewers) GAPS → fixed (weak* continuity, C^∞ levels, E⁻ clause, base case, TX
  bug); round 2 GAPS → fixed (Sard regularity, Jordan scope).
- thmO.md: round 2 NO GAPS.
- thmP.md: 4 rounds (Lemma S added, mod-2 degree wording, (G5) dependence, odd-a remark, dimension label) → all fixed.
- Whole package: 3 rounds GAPS (Q7-E narrowed to abstract predicates + standalone degree condition; n₂ > 0 prefixes;
  N/T3 as encoder predicates and (0,1,2,3) re-certified without N; §9 wording; d = 1 case; census independence claim)
  → fixed; final round (run bf72a349): **NO GAPS**.

## Files (Borsuk/agents/eqtop/)
schema.md (schema, Theorem E, Lemma 2, budget, census, barrier, item 3), thmP.md (Lemmas A, B, S, C; Theorem P),
thmO.md (Theorem O), shapes_sat.py (SAT census; --dimacs-dir writes CNF for kissat/drat-trim), enum_topo.py (enumeration,
automorphisms, homology, cup pairing), manifold_check.py (link homology, bistellar certificates), out/census.jsonl,
out/census_every.jsonl, out/s0123_Tn.jsonl, out/manifold_*.json, aws/hs_0_1_2_4.jsonl, aws/hs_0_2_3_4.jsonl,
out/cnf/ (gitignored; regenerate: shapes_sat.py --shapes 0,1,2,3 --modes Tn --dimacs-dir out/cnf, then kissat, drat-trim).

## Suggested TREE line (n = 5–8 table)
| Q8 | n = 5–8: equality-case (OpenAI #156-type) obstructions beyond the index ceiling, as graded spectral structures (GSS) | dead by proof within scope (index-tight GSS; Theorem E's support-complex predicates + standalone mod-2 degree condition), d ≤ 8: shapes are sphere, simplex, (0,1,2) [ℝP², d = 5], (0,2,4) [ℂP², d = 8] (Lemma 2, Theorem P); predicates SAT (forced ∂Δ, discrete, ℝP²₆, ℂP²₉); degree condition holds wherever F2 applies (collapse for spheres; u² ≠ 0). Parked beyond scope; reopen trigger: a predicate coupling one admissible map on X and on the partner sets R(x) that fails for ℝP²₆/ℂP²₉ | – | agent eqtop |

## Suggested NOGO lines (Proved, exact scope)
- Equality route (d ≤ 8) — for index-tight GSS in ℝ^d, d ≤ 8, Theorem E's support-complex predicates are satisfiable and,
  wherever F2 applies (n_k ≥ 1), the standalone degree condition holds, so OpenAI's contradiction (Thm 6.5) has no analogue — agents/eqtop/schema.md §8,
  thmP.md. Not covered: arguments coupling one admissible map on X and on the partner sets.
- Depth-3 dimension law — index-tight depth-3 GSS with n₂ = a ≥ 1 have shape (0, a, 2a), a ∈ {1, 2, 4, 8} (odd a ≥ 3 by
  the Euler class; even a by Adams [lit]); for n₂ > 0, depth ≥ 4 needs d ≥ 9 — thmP.md, schema.md §4.
- ℤ₂-equivariantly monotone invariants of the box space (SW height, coindex, Fadell–Husseini) give colouring bounds ≤ d + 1
  — schema.md §9.
Open (parked): ℤ_p K_p-measure-complex index cap; reopen trigger: a comparison theorem with the ℤ₂ box complex, or an
X ⊂ ℝ^d with ind_{ℤ_p} M_p(X) > d.
