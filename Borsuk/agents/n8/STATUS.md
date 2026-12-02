DONE
2026-12-01 23:17 UTC

## Answer (n = 8 disproof lane)
No natural continuum in ℝ⁸ needs 10 parts, and no index-type topological argument can ever show 10 in ℝ⁸ (other topological arguments are not excluded; orchestrator correction, review 2026-12-02_1218). OpenAI's 11th part in ℝ⁹ comes from the rank-4 real equality case of ℝP³, which cannot be carried into ℝ⁸ (T2); the Jordan structures that do fit ℝ⁸ (ℂP², S⁷, joins) have realisable equality cases, and every set whose diametral pairs are spectrally aligned inherits ℂP²'s 9-cover (Lemma S). The brief's four classes are closed below.

## Claims (proved = a fresh reviewer found no gaps)
| claim | status | file |
|---|---|---|
| Lemma T: compact X ⊂ ℝ^d ⇒ ind_ℤ₂ M(X) ≤ d (measure box space; Γ = (barycentre difference, mass difference) ≠ 0 since ⟨x−y, x′−y′⟩ = D² − ½|x−x′|² − ½|y−y′|² ≥ 0); every Lovász/box-complex/OpenAI-index bound is ≤ d + 1 | proved (R1, R2 fixed; R1′) | lemma_T.md |
| Lemma D: if the convex diametral directions miss a direction, index bounds ≤ d (dim_H V(X) ≤ d − 2 suffices) | proved (R1′) | lemma_T.md |
| T2: no continuous φ: ℝP³ → ℝ⁸ (ℂP² → ℝ⁷, ℝP² → ℝ⁴, ℍP² → ℝ¹³) with diam > 0 keeps all orthogonal pairs at the diameter; min over orthogonal pairs ≤ √(d/(d+1))·diam; sharp | proved (R2, R1′) | lemma_T.md |
| T1 (graph corollary: KG/SG with χ ≥ d+2 never map into ℝ^d diameter graphs; proves R069's Schrijver observation) | proved as corollary; overlaps agent graph, left to them | lemma_T.md |
| Lemma S: compact X ⊂ trace-one Herm₃ ≅ ℝ⁸ whose diametral pairs have orthogonal top (or bottom) eigenspaces splits into 9; S1: every U(3)-invariant convex body W_K and every subset of equal diameter splits into 9 (incl. singular constant-width bodies, K = D₃-symmetric Reuleaux polygons) | proved (R5, R5′) | spectral.md |
| Class 1, sections Y_B of ℝP³ (ℝ⁸): (3,1) b ≤ 8; two planes b ≤ 7; isotropic tori b ≤ 7 (8 at λ = cos π/7); projective Clifford torus b = 7 exactly | proved (R3, R4 fixed; R3′) | sections.md |
| Class 1: general tori 4–6 parts, cones 4–7 | numerical | sections.md, out/sweep*.jsonl |
| Class 1: every section has index ≤ 7 | sketch (Lemma D + dimension count) | sections.md |
| Class 2: orbits with unique partners or −v ∈ G·v: b ≤ dim + 2 ≤ 9 — Spin(7)/SU(4)/Sp(2) (S⁷, 9), SU(2) spin-3/2 ≤ 5, U(2) ≤ 6, SO(4)×SO(2) ≤ 8, SU(3) flags ≤ 8, ℂP² = 9, SO(3) on ℝ³⊕Sym₀ ≤ 8 | proved (R6, R6′) | orbits.md |
| Class 3: perturbations of ℂP² with ‖φ − ι‖∞ < 8.17·10⁻⁷ split into 9 (certified margin 0.00215 rad); relations cannot be thickened (r + p ≤ 7) | proved (R6′) | deformations.md |
| Class 3: ℂP², ℝP², ℝP³ first-order rigid under deformations keeping all orthogonal pairs diametral (polynomial degree ≤ 4, 5, 3; SVD gaps ≥ 10¹⁴) | numerical | deformations.md, rigidity2.py |
| Class 4: #156's inputs I1–I6 and where each fails in ℝ⁸ | analysis | lemma_T.md |
| Cross-lane n = 7: hyperplane sections of ℂP² (ℝ⁷) need 3–7 parts; index ≤ 6 | numerical + sketch | sections.md C1.5 |
Novelty: Lemma T — general box-complex theory known (Matoušek–Ziegler; Martinez-Figueroa arXiv:2207.13892 caps neighbourhood-complex bounds of random ε-distance graphs on S^d at d+2); diameter-graph/continuum form not found. Lemma S, S1, T2: not found (closest arXiv:2611.08198, ℝP² ⊂ ℝ⁵ not coverable by six unit balls).

## Files (Borsuk/agents/n8/)
lemma_T.md, spectral.md, sections.md, orbits.md, deformations.md; scripts lemmaT_check.py, spectral_check.py, twoplanes_check.py, sections.py, sections_sweep.py, cp2_sections.py, rigidity.py, rigidity2.py, cp2_margin.py; out/ (sweep1, sweep2, cp2sec JSONL).

## Suggested TREE lines (n = 5–8 table)
- Q5 → status: dead by proof for supersets/unions of ℂP² (Lemma R), all Jordan-spectral sets in ℝ⁸ incl. every U(3)-invariant convex body (Lemma S), continuous images of ℝP³ (T2), C⁰-perturbations of ℂP² < 8.17·10⁻⁷, hyperplane sections of ℝP³ of types (3,1), two planes, isotropic tori (Clifford b = 7); numerical ≤ 7 for general tori/cones; relation-preserving deformations first-order trivial (numerical). Rounds: + agents/n8.
- New Q7 (all n): index ceiling — index-type topological bounds ≤ d + 1 in ℝ^d (Lemma T; not all topological bounds, audit agents/simplex8/audit.md); a disproof needs an equality-case or counting argument; proved.

## Suggested NOGO lines
Proved:
- Index ceiling — compact X ⊂ ℝ^d has ind M(X) ≤ d; box-complex/Lovász/OpenAI-index bounds never exceed d + 1 — agents/n8/lemma_T.md.
- Folding projector sets — no continuous ℝP³ → ℝ⁸, ℂP² → ℝ⁷, ℝP² → ℝ⁴ keeps all orthogonal pairs diametral; some orthogonal pair ≤ √(d/(d+1))·diam — lemma_T.md (T2).
- Spectral sets (n = 8) — diametral pairs with orthogonal top/bottom eigenspaces ⇒ 9 parts; every U(3)-invariant convex body of ℝ⁸ and its equal-diameter subsets — spectral.md.
- Sections of OpenAI's ℝP³ (n = 8) — (3,1) ≤ 8, two planes ≤ 7, isotropic tori ≤ 8, Clifford torus = 7 — sections.md.
- Orbits in 8-dim representations with unique or antipodal partners — b ≤ dim + 2 ≤ 9 (all brief examples) — orbits.md.
- ℂP² perturbations of C⁰-size < 8.17·10⁻⁷ split into 9 — deformations.md.
Numerical: general (2,2)/cone sections ≤ 7; ℂP², ℝP², ℝP³ first-order rigid; ℂP² sections in ℝ⁷ ≤ 7.
Parked: n = 8 continua — trigger: a non-spectral index-tight set (ind M = 8) with an equality-case obstruction at 9 labels.
