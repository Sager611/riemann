# N5END — n = 5, three-contact endpoint r = 1/3: lower bounds on the optimal margin; rule tests (agent a research track)

Labels: **certified** (exact data + kissat/DRAT + drat-trim, independent re-check), **proved** (N5END_proofs.md; three fresh
reviews, final NO GAPS), **numerical**. Setting: ℝ⁵ = W ⊕ Π, W ∋ contacts p₀, p₁, p₂ (unit equilateral triangle, centre 0,
|p_i|² = 1/3), Π = W^⊥ ≅ ℝ³, x = (w, b); Ω₃ = B̄(0, 1/√3) ∩ ⋂ B̄(p_i, 1); admissible X: X ⊂ Ω₃, contacts in X, diam X ≤ 1.
For finite X, β₆(X) := sup{t > 0 : the graph {pairs at distance ≥ t} is not 6-colourable} (sup ∅ = 0; a maximum when the set
is nonempty). Rule with margin T < 1: every finite admissible X has a 6-colouring with all monochromatic pairs < T.
Borsuk at the endpoint ⟺ some rule has a uniform margin T < 1 (compactness; N5END_proofs.md Setting). Every result below is a
**lower bound on the optimal margin** (or a test of one rule): it refutes margins below its cutoff and leaves [cutoff, 1) open.

## Results
| result | status | evidence |
|---|---|---|
| R1. An admissible set of 858 exact points (contacts in ℚ(√3), others rational) on which every 6-colouring has a monochromatic pair ≥ a := √(809999/10⁶) = 0.89999944… | **certified** | cert/far090.json; far_cert5.py; independent far_check5.py (python -O, fresh CNF) CERTIFIED (cert/far090_check.out). Found by cegar5b.py; best numerical β₆ = 0.900148 (1,500 points) |
| R2. Band graph G[q, 1], q := √(84639/10⁵) = 0.91999456…, not 6-colourable on 287 exact points of the framed slab Ω₃^{F2} | **certified** | cert/bandF2_092.json; band_cert5.py; independent band_check5.py VERIFIED (cert/bandF2_092_check.out) |
| R3. Band graph G[√(80999/10⁵) = 0.89999444…, 1] not 6-colourable on 179 points of Ω₃^F (and on 188 points of Ω₃^{F2}) | **certified** (179: re-check log cert/band090_check.out; 188: single implementation) | cert/band090.json, bandF2_090.json |
| R4. Band G[√(86489/10⁵) = 0.92999…, 1] UNSAT on 332 points of Ω₃^{F2} | numerical (remote band CEGAR); exact certificate run not completed | aws/bandF2_0.93_7.log |
| R5. T*₅ ≥ √(2/3) (contacts + centred Π-tetrahedron, K₇) | **proved** (P2) | N5END_proofs.md |
| R6. Contact star: every rule has T ≥ m₅ = 0.870673… (general n: m_n, m₄ = 0.866, m₈ = 0.887, m_n → 1) | **proved** (P5; Schmidt's spherical isodiametric inequality) | N5END_proofs.md |
| R7. Six classes cannot cover all transverse directions (S² ⊂ Π) if each class must be pairwise non-obtuse | **proved** (P4) | N5END_proofs.md, acute_cover.py |
| R8. Lemma Q (non-contact unit pairs have obtuse Π-parts) holds in every dimension; WLOG frames F, F2 | **proved** (P3, P6) | N5END_proofs.md |
| R9. Below the endpoint (equilateral contacts of radius √r): numerical witnesses β₆ = 0.9006, 0.9000, 0.8955, 0.8809, 0.8801, 0.8766 at r = 0.33, 0.325, 0.32, 0.31, 0.30, 0.295 | numerical | aws/far_r*.log |
| R10. Same CEGAR method: n = 4 0.8969 (cex4 certified 0.902793); n = 6 ≥ 0.895 at 1,139 points | numerical | aws/far_D4.log, far_D6.log |

## Barrier → rule it refutes → what survives at r = 1/3 (a failed rule is not a failed row)
| barrier | refutes | survives |
|---|---|---|
| R1 | every rule (X-dependent included) claiming margin T < a; any reduction needing such a margin (n = 4 analogue: SNAP needed ≤ 0.887) | every margin T ∈ [a, 1); no rule attaining a value is claimed |
| R2 (R3) | every fixed (contacts-only) partition of Ω₃, and every fixed partition of the slab Ω₃^{F2} that keeps framed sets in place, guaranteeing T < q (resp. < 0.89999444…) | fixed partitions with T ≥ q (open; n = 4: fixed partitions critical within ≈ 1 %); all set-dependent rules |
| R6 | every rule claiming T < m₅ (weaker than R1, but proved and dimension-general) | as for R1 |
| R7 | the direct transfer of n = 4's quarter argument (Theorem R, S120, D3E: direction classes made non-obtuse via Lemma Q, plus reserved contact colours) | other direction-based rules, adaptations of S120, rules mixing W- and Π-information |
| completion-simplex Voronoi rule (numerical) | on one CEGAR set none of 2,000 sampled completion frames gave an observed margin below 0.9875 (another set: 1.0); untested frames remain open | — |
| Haar / aligned central fans (numerical) | at T = 0.95 the sampled mean number of bad cells exceeded 1 (≥ 2.9) on CEGAR sets: the first-moment (union) bound does not certify success there; other rotation distributions, sharper bounds or a chosen rotation are not excluded | aligned fans with a chosen Π-rotation: good rotations observed at 0.95 (fraction 0.044); union bound at 0.99: mean 0.33 |

## Notes (numerical, records)
- Star sample: on S³ with 5 colours, sampled critical angles 117.06° (840 points), 119.32° (1,440); isodiametry gives ≥ 121.1°
  (proved, R6); the simplex Voronoi partition gives 131.81° (upper value √(5/6) = 0.912871… for what the star alone can force).
- Row-top witness: a witness containing the m regular contacts (2 ≤ m ≤ n) and a full admissible transverse sphere S^{n−m} of
  radius ½ needs m + (n − m + 2) = n + 2 colours if no colour is shared (Lusternik–Schnirelmann); on that witness a contact colour
  must be shared with the sphere. This is a statement about that witness only.

## Decision (for the review)
- Certified lower bounds on the optimal margin at the endpoint are close in dimensions 4 and 5 (0.902793 vs a = 0.89999944…);
  fixed partitions need ≥ q = 0.91999456… (certified). Below the endpoint numerical witnesses gave 0.8766–0.9006 at the six
  sampled radii. Neither an ordering of the optimal margins of n = 4 and n = 5 nor a window-wide bound follows.
- The direct quarter argument of n = 4 fails in ℝ⁵ (R7), and no replacement is established here; set-dependent fan rotations
  (aligned central fans with a chosen Π-rotation) remain the numerically viable candidates. No 6-colouring rule with a proved
  uniform margin at r = 1/3 was found; the row is open.
