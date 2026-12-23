# Three contacts at r = 1/3: distance identity, projection lemma, finite reduction

Status: §1–4, §6, §7, §9 and §10 are **proved** on paper here, not yet reviewed. §5 and §8 are **numerical**. The identity (N), the bound b·b′ ≤ −a·a′ ≤ 0 of Lemma 1 and the combinatorial core of Lemma 2 are also checked in [Lean](Endpoint.lean).

Units: scale by √3, so a unit pair has squared distance 3. W ⊕ Π = ℝ² ⊕ ℝ²; the contacts p₀, p₁, p₂ ∈ W form an equilateral triangle on the unit circle (at r = 1/3 nothing else is possible). Ω = {x : |x| ≤ 1, |x − pᵢ|² ≤ 3 for i = 0, 1, 2}. A set X is **admissible** if {p₀, p₁, p₂} ⊂ X ⊂ Ω and |x − y|² ≤ 3 for all x, y ∈ X. Write x = (u, b), B = |b|, θ the bearing of b ≠ 0. X may be any compact set; nothing below depends on its size.

## 1. Coordinates and one identity
For x ∈ Ω put δ = 1 − |x|² ≥ 0 and aᵢ = (1 + δ)/3 + (2/3) u·pᵢ. The contact constraint |x − pᵢ|² ≤ 3 is u·pᵢ ≥ −(1 + δ)/2, that is aᵢ ≥ 0. Also Σaᵢ = 1 + δ. Since Σ pᵢpᵢᵀ = (3/2)·Id on W, 3 a·a′ = (1 + δ)(1 + δ′) + 2u·u′, hence for all x, x′ ∈ Ω

> 3 − |x − x′|² = 3 a·a′ + 2 b·b′ − δδ′.  (N)

So a pair is compatible iff 3a·a′ + 2b·b′ ≥ δδ′, and it is a unit pair iff equality holds. Taking x′ = x gives B² = 3/2 + δ²/2 − (3/2)|a|², so |a|² ≤ 1 + δ²/3. Marks: x has mark i when aᵢ is maximal. x touches pᵢ iff aᵢ = 0. The contacts are the points with exactly one nonzero coordinate (shown below).

## 2. Projection lemma
**Lemma 1.** Let x, x′ ∈ Ω be a unit pair, neither of them a contact. Then b·b′ ≤ −a·a′ < 0. In particular the transverse angle of every such pair is larger than 90°, and a closed arc of bearings of length 90° contains no unit pair of non-contacts.

*Proof.* From 3 = |x − x′|² ≤ 2(|x|² + |x′|²) we get δ + δ′ ≤ 1/2. Let m = max aᵢ and τ = 1 + δ − m, the sum of the other two coordinates.
1. τ ≥ δ. The other two squares sum to at least τ²/2, so h(τ) := (1 + δ − τ)² + τ²/2 ≤ |a|² ≤ 1 + δ²/3. h decreases on τ < (2/3)(1 + δ), and δ lies in that range. If τ < δ, then h(τ) > h(δ) = 1 + δ²/2, a contradiction.
2. m ≥ (1 + δ)/3 ≥ δ, because δ ≤ 1/2.
3. a·a′ ≥ δδ′. If the maxima are at the same index, a·a′ ≥ mm′ ≥ δδ′. Otherwise order the indices so that a = (m, q, σ), a′ = (q′, m′, σ′) with q + σ = τ, q′ + σ′ = τ′. Since σ′ ≤ τ′ and σ ≤ m,
 a·a′ = mτ′ − (m − σ)σ′ + qm′ ≥ στ′ + qm′ ≥ τ·min(τ′, m′) ≥ δδ′.
4. By (N), 2b·b′ = δδ′ − 3a·a′ ≤ −2a·a′.
5. If x has only one nonzero coordinate, then τ = 0, so δ = 0 and a = eᵢ, that is x = pᵢ. Hence two non-contacts have at least two nonzero coordinates each, the supports meet, and a·a′ > 0. ∎

## 3. Finite reduction
A **template** 𝒯 = (C₀, …, C₄) consists of five closed sets with union Ω. Rₛ is the rotation of Π by s; it fixes W, so it maps Ω to Ω and templates to templates.

**Bad pairs.** 𝓑(𝒯) = {(x, y) ∈ Ω² : |x − y|² = 3, and some single cell C_c contains both}. Cells are closed, so the conventions are forced:
- *Seams.* A point on a seam belongs to every cell that meets there; a pair is bad as soon as one of these cells contains both ends.
- *Ties.* A point with two maximal coordinates lies in both owner cells, and is tested in both.
- *Marks.* Pairs in an owner cell share that mark. In a reserve cell all marks count, equal or not.
- *Contacts* are tested like other points. A bad pair needs no activation partner.

**Lemma 2.** Let 𝒯₁, …, 𝒯_L be templates and S a finite set of phases. The following are equivalent.
(i) Every admissible compact X has some s ∈ S and l such that the five closed sets X ∩ RₛC_c (cells of 𝒯_l) have diameter < √3.
(ii) The system **Sys(S, 𝒯)** has no solution: pairs (x_{s,l}, y_{s,l}) ∈ Rₛ𝓑(𝒯_l), one for each s ∈ S and each l, such that all these points are mutually at squared distance ≤ 3.
A solution of (ii) has at most 2|S|L points besides the contacts, whatever X was.

*Proof.* If X fails for (s, l), some X ∩ RₛC_c has diameter √3. It is compact, so the diameter is attained, by a pair of Rₛ𝓑(𝒯_l) inside X. If X fails for every (s, l), these pairs solve the system, because X is admissible. Conversely a solution together with the contacts is a finite admissible set (all its points lie in Ω), and it fails for every (s, l). ∎

So failure at all chosen phases is an N-partite clique problem, N = |S|L: one domain of bad pairs per part, constraints only between pairs of parts, and domains of equal template that are rotations of each other. A pair (x, y) has 8 coordinates and one equation, so each domain has dimension 7.

## 4. A band below 1/3
**Corollary 3.** If Sys(S, 𝒯) has no solution at r = 1/3, there are η > 0 and T < 1 such that every compact X of diameter √3 whose smallest ball has r ∈ [1/3 − η, 1/3] and three supporting contacts splits into five closed parts of diameter ≤ T√3. Both constants come from compactness; the argument gives no value.

*Proof.* Otherwise there are Xₙ with rₙ → 1/3 and Tₙ ↑ 1 without such a splitting. Move Xₙ so that its centre is 0 and its contacts lie in W. They have norm √(3rₙ) → 1, mutual distances ≤ √3 and 0 in their hull, so after a further rotation they converge to p₀, p₁, p₂. Every limit of points of Xₙ lies in Ω, so there are εₙ → 0 with Xₙ inside the εₙ-neighbourhood of Ω. The closed εₙ-neighbourhoods of the cells RₛC_c cover Xₙ. By assumption, for every (s, l) one of these five parts contains a pair at distance > Tₙ√3. Pass to limits for the finitely many (s, l), with a constant cell index. The limit pairs lie in Rₛ𝓑(𝒯_l) and are mutually compatible, which solves Sys(S, 𝒯). ∎

## 5. Templates in use (numerical information only)
Arc template with lengths ℓ₃ + ℓ₄ + ℓ_O = 360°: two reserve cells {B ≥ B₀, θ in an arc of length ℓ₃, resp. ℓ₄}; three owner cells {mark i, and B ≤ B₀ or θ in the arc of length ℓ_O}, B₀ just below 1/2. The plain three-sector rule is ℓ₃ = ℓ₄ = ℓ_O = 120°.
- Plain rule without activation partners: least-squares search still finds solutions with 24 pairs.
- Lengths free at each cut: no solution found from 6 cuts on; best residual 0.03 at 8 cuts, 0.08 at 12.
- Requiring same-mark partners for both ends of a pair (4 points per part instead of 2) makes the plain rule look infeasible from 5 residues on.

## 6. Path criterion, any number of points
X is admissible and compact. A point with mark i is a non-contact with aᵢ maximal; ties have several marks. A *same-mark pair* is a unit pair of non-contacts with a common mark. A non-contact is *active* if it lies in a same-mark pair.

**Facts.** (a) *A same-mark pair has transverse angle φ ≥ 120°.* The owner cone has angle 120°, so u·u′ ≥ −|u||u′|/2; and |u||u′| + BB′ ≤ |x||x′| ≤ 1 − (δ + δ′)/2. From |x − x′|² = 3, −b·b′ = 1/2 + (δ + δ′)/2 + u·u′ ≥ BB′/2 + (3/4)(δ + δ′) ≥ BB′/2.
(b) *Active points have B ≥ 1/9.* With a common maximal index a·a′ ≥ 1/9, and Lemma 1 gives BB′ ≥ −b·b′ ≥ a·a′.
(c) *Pairs with φ = 120° exactly start on a null set of bearings.* Equality in (a) forces δ = δ′ = 0, u = −t pⱼ, u′ = −t p_k with t ∈ [0, 1/2], j ≠ k. Take two such pairs of the same type (j, k), with parameters t, t′ and starts θ, θ + ψ, 0 ≤ ψ ≤ π/3. Compatibility of the first start with the second end reads BB′(cos ψ + √3 sin ψ) ≤ 1 − tt′. Now (1 − tt′)² = B²B′² + (t − t′)², BB′ ≥ 3/4 and cos ψ + √3 sin ψ ≥ 1 + 3ψ/π give ψ ≤ (t − t′)². Cut [0, 1/2] into n equal parts: the starts within one arc of length π/3 have measure at most n·(1/(2n))² → 0.

**Definition.** By Lemma 1, for a unit pair of non-contacts y, z the counterclockwise difference d of the bearings from y to z lies in (90°, 270°); call this a step y → z of length d. G(s) is the least lifted end of a path x′ → x → m → w of three steps with
 x′, x a same-mark pair, m and w active, lifted start of x′ at least s;
G(s) = +∞ if there is none. By (b) these paths form a compact set, so the minimum exists. G is nondecreasing and left-continuous, and G(s + 360°) = G(s) + 360°.

**Lemma 4.** If G(s) > s + 360° for some s, then X is a union of five parts of diameter ≤ T√3 for some T < 1.

*Proof.* By left-continuity the inequality holds on an interval (s − ε, s], so by (c) we may assume that no pair as in (c) starts at s. Give every non-contact one of its marks μ(x). Relative to s use the zones C = [0°, 120°), Low = [120°, 200°), Mid = [200°, 280°), High = [280°, 360°). For T < 1 call two points far if their distance exceeds T√3, and x T-active if some point with the same μ is far from it. Colour:
- pᵢ gets i; a point that is not T-active gets μ; a T-active point of C gets μ;
- a T-active x in Low gets 3 if a point of C with the same μ is far from x, otherwise μ(x);
- a T-active m in Mid gets 4 if a point of Low with colour 3 is far from m, otherwise 3;
- a T-active point of High gets 4.

Suppose that for Tₙ ↑ 1 there is always a far pair of one colour. By (N), |y − pᵢ|² = 3 − 3aᵢ ≤ 2 when y has mark i, so contacts are not involved, and both points are Tₙ-active. Pass to limits; the limits are active, hence non-contacts by (b), and the bearings lie in the closed zones.
 *Colour 0, 1, 2:* both points lie in C ∪ Low. One in C and one in Low is excluded by the rule for Low. Both in Low gives a unit pair within 80°, against Lemma 1. Both in C gives a same-mark pair within [0°, 120°], so φ = 120° and it starts at s, which was excluded.
 *Colour 3:* both in Low or both in Mid contradicts Lemma 1 again; Low–Mid is excluded by the rule for Mid.
 *Colour 4:* both in Mid or both in High contradicts Lemma 1. If m is in Mid and w in High, then m has colour 4 because of some x in Low with colour 3, which in turn has some x′ in C. In the limit x′ → x → m → w is a path as in the definition, starting at or after s and ending at or before s + 360°. This contradicts G(s) > s + 360°. ∎

## 7. Mean criterion
For a nondecreasing F: ℝ → ℝ with F(s + 360°) = F(s) + 360° let M(F) be the mean of F(s) − s over one period.

**Lemma 5.** If H(F(s)) ≤ s + c for all s, then M(F) + M(H) ≤ c.
*Proof.* Let I(z) = sup{y : H(y) ≤ z}. Then F(s) ≤ I(s + c), so M(F) ≤ M(I) + c. For almost all (y, z), z < H(y) iff y > I(z). Integrating 1[z < H(y)] − 1[z < y] over y in one period and z ∈ ℝ gives 360·M(H). The integrand is invariant under (y, z) ↦ (y + 360°, z + 360°), so we may integrate over z in one period and y ∈ ℝ instead, which gives −360·M(I). ∎

Let S(s) be the least end of a same-mark step starting at or after s, and E(s) the least end of two steps x → m → w with m, w active, starting at or after s.

**Theorem 6.** Let X be admissible and compact at r = 1/3, of any cardinality. If X has no partition into five parts of diameter < √3, then G(s) ≤ s + 360° for every s. Hence M(G) ≤ 360° and M(S) + M(E) ≤ 360°.
*Proof.* The first claim is Lemma 4. A path attaining G(s) has its point x at or after S(s), so E(S(s)) ≤ G(s) ≤ s + 360°; apply Lemma 5. ∎

So Claim P at r = 1/3, and with it a band below 1/3 by the argument of Corollary 3, follows from either inequality, for every admissible X:
> (★) M(G) > 360°,  or the separated form (★★) M(S) + M(E) > 360°.

(★★) no longer couples the two families: S concerns only same-mark pairs, E only two-step unit paths. **Both inequalities are open.**

## 8. Numerical information on (★)
Least mean found by constrained minimisation from random starts; upper bounds for the true infimum, not proofs.
- M(G) ≥ 375.3° in all runs (5, 7, 9, 12 paths per turn; 250 starts).
- M(S): least value 150.0°, attained by two unit triangles on the tie rays, offset by 60°. M(E) without the activity condition: least value 220.3°. Sum 370°.
- On a 120° window the bounds are weaker (S: 138.5°), so a purely local proof is not enough.

## 9. An explicit band for the transverse angle below 1/3
Now r ≤ 1/3, still with unit distance √3. Put R = 3r, so |x|² ≤ R and |pᵢ|² = R.

**Lemma 7.** Let r ∈ [657/2000, 1/3] = [0.3285, 1/3]. Every unit pair of the row whose transverse lengths are both at least 1/4 (in units of the diameter) has transverse angle larger than 60°.

*Proof.* Let x = (u, b), y = (v, c) be the pair and s = (R − |x|²) + (R − |y|²) ≥ 0. Suppose the angle is at most 60°. Then 2b·c ≥ |b||c| ≥ 3/16, because |b|, |c| ≥ √3/4 after scaling.
1. |b + c|² ≤ |x + y|² = 2|x|² + 2|y|² − 3 = 4R − 3 − 2s, and |b + c|² ≥ 3/8 + 3/16 = 9/16. So s ≤ s* := 2R − 57/32.
2. The contact constraint reads u·pᵢ ≥ −h_x with h_x = (3 − R − |x|²)/2 > 0. So u ∈ h_x T with T = {w : w·pᵢ ≥ −1 for all i}, a triangle. If θᵢⱼ are the central angles of the contacts, its vertices are −(pᵢ + pⱼ)/(R(1 + cos θᵢⱼ)), and for two different vertices t, t′
 −t·t′ = (tan(α/2) tan(β/2) − 1)/R, where α, β are the two central angles next to the shared contact.
 Contacts are at distance ≤ √3, so cos θᵢⱼ ≥ −κ with κ = 3/(2R) − 1 < 1, and tan²(θᵢⱼ/2) ≤ (1 + κ)/(1 − κ). Hence −u·v ≤ h_x h_y · 2κ/(R(1 − κ)) = 2h_x h_y K, with K = (3 − 2R)/(R(4R − 3)).
3. From |x − y|² = 3, 2b·c = |x|² + |y|² − 3 − 2u·v ≤ 2R − 3 − s + 4K h_x h_y ≤ g(s) := 2R − 3 − s + K(3 − 2R + s/2)², since h_x + h_y = 3 − 2R + s/2.
4. g′(s) = −1 + K(3 − 2R + s/2) ≥ −1 + (3 − 2R)²/(R(4R − 3)) ≥ 0 for R ≤ 1. So 3/16 ≤ g(s*) , that is K(135/64 − R)² ≥ 45/32. The left side decreases in R, and at R = 1971/2000 it is smaller than 45/32. Contradiction. ∎

At r = 1/3 Lemma 1 is much stronger (angle above 90°, no lower bound on the lengths).

## 10. A class that splits, at any multiplicity
**Proposition 8.** Let X be admissible and compact at r = 1/3. Let Φ be the least transverse angle of a unit pair of active points and Δ the largest transverse angle between two active points. If Δ < 2Φ − 60°, then X splits into five parts of smaller diameter. In particular this holds if every active point has B ≥ 0.88.

*Proof.* Otherwise phases s = 0° and s = 60° both fail (Theorem 6). A failing path at 0° has steps of length at least 120°, Φ, Φ and total at most 360°, so x′ ∈ [0°, 240° − 2Φ]. In the same way the path at 60° has its second point x₂ ∈ [180°, 420° − 2Φ]. The difference lies in [2Φ − 60°, 420° − 2Φ], so the active points x′ and x₂ have transverse angle at least 2Φ − 60° > Δ, a contradiction.
Now let all active points have B ≥ β = 0.88. For a unit pair |u|² ≤ 1 − B², |u′|² ≤ 1 − B′², so cos φ ≤ (2√((1 − B²)(1 − B′²)) − 1)/(2BB′). On [β, 1]² the derivative in B has the sign of 1/2 − √((1 − B′²)/(1 − B²)); an interior critical point would need this and the symmetric equation, which is impossible, so the maximum is on the boundary and equals 1/(2β²) − 1 ≈ −0.3543. Hence Φ ≥ 110.7°. For any two active points |b − b′|² ≤ 3 gives cos ≥ (B² + B′² − 3)/(2BB′), which increases in B and B′, so cos ≥ 1 − 3/(2β²) ≈ −0.9370 and Δ ≤ 159.6° < 161.4° ≤ 2Φ − 60°. ∎

The bound 0.88 is just above the tie-ray value √3/2 ≈ 0.866, where antipodal active points first occur.
