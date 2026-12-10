# Type-3 crux (m = 3, r = 1/3): what is proved, what remains (agent crux, 2026-12-02)

Setting: K ⊂ ℝ⁴, diam K = 1, minimal ball B̄(o, 1/√3), contacts p, q, r ∈ K a unit equilateral triangle centred at o
(the type-3 crux). w-coordinates and the depth δ = 1/3 − |x|² as in PAIR.md / S120_note.md.

## Proved
| item | statement | status |
|---|---|---|
| F3 band principle | a fixed partition only needs no pair at distance in [1 − ε, 1] inside a class | proved (elementary) |
| band barrier | every closed 5-colouring of Ω₃^fr has a class with a pair at distance in [0.9799, 1] | certified (2,203 exact points, kissat + drat-trim VERIFIED) |
| β₅ barrier | far graph of 3,576 exact points of Ω₃^fr at 0.9899 not 5-colourable | kissat UNSAT, drat-trim running |
| Lemma D3 | finite spherical set at 120° with a triangle: some contact's neighbour directions miss a half-open b-quarter | proved, 2 reviewers |
| Theorem S120 | finite spherical sets at 120° containing a triangle split into 5 | proved (D3 + sph Tri120) |
| Corollary | finite crux sets whose contact-plane projections lie in the contact triangle split | proved, reviewer |
| Lemma Q | finite crux sets: every edge between non-contacts has ⟨b, b′⟩ < 0 (bulges included) | proved, reviewer |
| Theorem R | finite crux set splits if for some labelling/quarters no edge joins N(p) ∩ Q_j and N(q) ∩ Q_j′ | proved, reviewer |
| Proposition D3E | D3's chain with bulge excess E = A^iA^j/\|b\|²: shallow shadows (E < √2) cannot all be 90°-dense; finite crux sets with shallow contact neighbours split | proved, reviewer |
| Proposition N | constant-width K splits into k ⇔ closed k-cover of S^{n−1} with antipodal-free normal-cone saturations (margin-free) | proved, reviewer |
| Theorem FS | constant-width K with finitely many singular points splits into n+1 ⇔ diameter graph of the singular set is (n+1)-colourable | proved, reviewer; novelty review: not found |
| Theorem SR (+ Lemma P) | constant-width K ⊂ ℝⁿ splits into n+1 ⇔ the closure of its singular set does (any n; Hadwiger = smooth case) | proved, 3 reviewers (2 definition gaps repaired, then NO GAPS); novelty review: not found |
| Corollary FS-crux | constant-width crux bodies with finitely many singular points split if the singular contact neighbours are shallow or bulge-free; otherwise ⇔ Lemma X | proved, reviewer |

## Open, with evidence
- **Lemma X (finite crux):** a cross-edge-free choice in Theorem R always exists. Sufficient: Claim D3′ — for some ordered pair
  (v, w) the neighbours of v that have an edge to a neighbour of w have b-directions missing a half-open quarter. Evidence:
  2,600 random/adversarial exact-edge sets (incl. 1,500 with all three shadows dense, up to 108 cross edges each): TRI2 always
  works; a CEGAR adversary targeting TRI2 stalls (cannot place blocking points); D3′ held on all sets tested so far.
  Lemma X ⇒ every FINITE diameter-1 set at the crux splits.
- **Compact sets** (the project's target) need the ε-band graph. Points near a contact behave like the contact; with fat contacts
  V_v (b-radius ρ_v) the common near-partners of V_p and V_r lie within b-radius ≈ √(ρ_p² + ρ_r² + 4ε) of q, because the partner
  spheres S_p, S_r are tangent at q. Consequences:
  - TRI (one contact's quarter-type near-partners miss a closed quarter) needs only ρ_p² ≥ ρ_q² + ρ_r² + 4ε: robust. For complete K
    the b-image of the normal cone N(p) is a convex cone; if it is ≠ ℝ² (contained in a half-plane) the partners' b-directions lie in
    the opposite closed half-plane and TRI applies with a 45° margin (Case I; proof = robust Lemma Q + this; not yet written).
  - Case II: all three normal cones b-full ⇒ each contact is pointed (|b| ≤ C · contact-plane distance near it), so the common
    near-partner regions shrink quadratically and TRI2 with fat contacts has no regress; it needs a robust Lemma X.
  - TRI2 without pointedness is critically impossible (ρ_q² ≥ ρ_p² + ρ_r² + 4ε and ρ_p² ≥ ρ_q² + ρ_r² + 4ε).
- (08:00 UTC) By Theorem SR the compact crux is exactly: split the singular closure V̄ (∋ p, q, r) of each constant-width crux
  body. Finite V̄: the finite crux theory (FS-crux). Polytope-like bodies (ball polytopes): V̄ = singular skeleton, a finite face
  complex — splitting it is a finite combinatorial problem on faces and their dual (diametral) faces.
- (Superseded 07:27 UTC) Position-space robustifications are critical in every form tried; the normal-cone formulation (FS_note.md)
  avoids margins entirely: bodies with finitely many singular points reduce exactly to the finite crux. Remaining: Lemma X (finite;
  canonical form Lemma X″ = Q_1 centred in the D3E contact's shallow gap, some (q, j′) free: 731/731 sets, canonical adversary
  stalls), and bodies with infinitely many singular points (ridges; FS's locally constant colouring cannot separate p, q, r along
  a connected singular set).

## Files
SR_note.md (SR, Lemma P), FS_note.md (N, FS), review/SR_review_{1,2,3}.md, S120_note.md (D3, S120, Q, R, D3E with proofs), review/FS_review_1.md, review/D3E_review_1.md, review/S120_review_{1,2}.md, review/Q_R_review_1.md, PAIR.md, dense3.py, dense3b.py,
tri_rule_test.py, x3_adversary.py, d3prime_test.py, complete_check.py, crux_band.py, crux_cert.py (--band), aws/band/ (certificate).
