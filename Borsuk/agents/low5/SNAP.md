# Lemma SNAP — near a face of the contact simplex, K reduces to a 3-/4-contact set (agent low5)

Status: PROVED (elementary). Reviewer 2026-12-02 ≈11:10 UTC: "no gap in Steps 1–5, the geometric corollary, or the compactness
argument"; GAPS in presentation only (uniform cutoffs, a ratio, the word "splits") — fixed below.
Applies to every compact K ⊂ ℝ⁴ (no finite-only step, hence no compact bridge needed).

## Notation
K ⊂ ℝ⁴ compact, diam K = 1, smallest enclosing ball B̄(o, R), r = R² ∈ (1/4, 2/5]. A *k-contact representation* is a set F of
k affinely independent contacts (points of K ∩ S(o, R)) with o in the relative interior of conv F. For a compact J let
t(J) := min over closed 5-covers of J of the largest part diameter (attained; J splits iff t(J) < diam J). t is 2-Lipschitz for
the Hausdorff distance (thicken the parts).
𝒯(ρ) := sup { t(J) : J ⊂ ℝ⁴ compact, diam J = 1, J has a 3- or 4-contact representation, r_J ≥ ρ }.

## Lemma SNAP
Let F ⊂ K ∩ S(o, R) be k ∈ {3, 4} affinely independent contacts, o_F the orthogonal projection of o onto aff F, d = |o − o_F|,
and assume o_F ∈ conv F and r − d² > 1/4. Put R′ = √(r − d²), t = d + √(1 − r + d²) and
  ε* = (d + R − R′)/(R + t)  (= d/(R + √(1 − r)) + O(d²)).
Then K admits a closed 5-cover with parts of diameter ≤ 𝒯(r − d²)/(1 − ε*). In particular K splits if ε* < 1 − 𝒯(r − d²).

**Proof.** If d = 0, o_F = o and K itself has a ≤ 4-contact representation (minimal-support convex representation of o by
points of F), so t(K) ≤ 𝒯(r); take ε* = 0. Let d > 0 and e = (o − o_F)/d (unit, orthogonal to aff F). Put z = o − t e and the
homothety σ(x) = z + (1 − ε*)(x − z). Let K′ = σ(K) ∪ F. (0 < ε* < 1: numerator > 0 and (R + t) − (d + R − R′) = t − d + R′ > 0.)
1. *Contacts on the new sphere.* For p ∈ F, p − o_F ⊥ e, so |p − o_F|² = |p − o|² − d² = R′², and
   p − z = (p − o_F) + (t − d) e gives |p − z|² = R′² + (t − d)² = (r − d²) + (1 − r + d²) = 1.
   (z is the point of the normal line o − s e farthest from o with |p − z| ≤ 1 for all p ∈ F.)
2. *diam K′ ≤ 1.* For x, y ∈ K: |σ(x) − σ(y)| = (1 − ε*)|x − y| ≤ 1. For p, p′ ∈ F ⊂ K: |p − p′| ≤ 1. For p ∈ F, x ∈ K:
   |p − σ(x)| ≤ |p − σ(p)| + |σ(p) − σ(x)| = ε*|p − z| + (1 − ε*)|p − x| ≤ ε* + (1 − ε*) = 1 (step 1, p ∈ K).
3. *K′ ⊂ B̄(o_F, R′).* σ(o) = o − ε* t e, so σ(o) − o_F = (d − ε* t) e, and σ(K) ⊂ B̄(σ(o), (1 − ε*)R). With g = R − R′:
   d − ε* t = (dR − g t)/(R + t) ≥ 0 [g = d²/(R + R′) and t ≤ d + 1, so g t ≤ dR ⟸ d(d + 1) ≤ R(R + R′); with a := r − 1/4 ≤ 0.15,
   d < √a and R′ > 1/2 (hypothesis r − d² > 1/4): d(d + 1) < a + √a < a + 1/2 ≤ R² + R/2 < R(R + R′)], and
   |d − ε* t| + (1 − ε*)R = [dR − g t + R(R + t − d − g)]/(R + t) = (R − g)(R + t)/(R + t) = R′.
   Hence every point of σ(K) is within R′ of o_F; F ⊂ S(o_F, R′) by step 1.
4. *Smallest ball of K′.* o_F = Σ μ_p p with convex weights μ on F. For any centre c, Σ μ_p |p − c|² = R′² + |c − o_F|², so a ball
   containing F with centre c ≠ o_F has radius > R′: B̄(o_F, R′) is the smallest ball of K′, with unique centre. A minimal-support
   convex representation of o_F by points of F is affinely independent with positive weights, a k′-contact representation of K′,
   k′ ≤ 4; k′ = 1 forces R′ = 0 and k′ = 2 forces diam K′ ≥ 2R′ > 1, so k′ ∈ {3, 4}.
5. *Rescale.* J = K′/diam K′ has diameter 1, a 3- or 4-contact representation and r_J = R′²/(diam K′)² ≥ r − d². So J has a
   closed 5-cover with parts of diameter ≤ 𝒯(r − d²); scaling back, K′ ⊇ σ(K) has one with parts ≤ 𝒯(r − d²) diam K′ ≤ 𝒯;
   restrict to σ(K) and pull back by σ⁻¹ (distances × 1/(1 − ε*)). ∎

**Remark (window, PROVED).** In step 5, diam K′ ≥ diam σ(K) = 1 − ε*, so r_J = R′²/(diam K′)² ∈ [r − d², (r − d²)/(1 − ε*)²]
(and r_J ≤ 3/8 for four-contact J, ≤ 1/3 for three-contact J). Hence 𝒯(r − d²) may be replaced by the sup of t(J) over r_J in this
window. Used in SHAPEMAP.md (which shapes disappear for each PROVED margin).

## Corollary SNAP5 (five contacts)
Let K have a five-contact representation, contact simplex Δ = conv{p_1..p_5} ∋ o (interior), weights λ_a, heights
h_m = dist(p_m, H_m), H_m = aff{p_a : a ≠ m}. Then dist(o, H_m) = λ_m h_m, and for an interior point the nearest boundary point of
a simplex is the foot on the nearest facet hyperplane (the ball B̄(o, d) ⊂ Δ touches H_m inside Δ ∩ H_m = facet). So
  d := dist(o, ∂Δ) = min_m λ_m h_m, attained at m with o_{T_m} ∈ conv T_m (T_m = {p_a : a ≠ m}),
and Lemma SNAP applies with F = T_m whenever r − d² > 1/4:  **K splits whenever ε*(r, d) < 1 − 𝒯(r − d²).**
Bound on d: h_m ≤ |p_m − o| + dist(o, H_m) = R + λ_m h_m, so λ_m h_m ≤ R λ_m/(1 − λ_m); with λ_min ≤ 1/5:
  **d ≤ R λ_min/(1 − λ_min) ≤ R/4** (equality only for the regular simplex). Hence r − d² ≥ 15r/16 > 1/4 always.
Numbers (snapnum.py, snapnum2.py; tables below for r ∈ [0.3, 3/8] unless stated):
- ε*/d → 0.722 (r = 0.3), 0.717 (1/3), 0.713 (3/8) as d → 0; ε*/d ≤ 0.733 for r ∈ [0.3, 3/8], 0 < d ≤ 0.1
  (not beyond: r = 0.27, d = 0.1 gives 0.741); d = 0.03, r = 1/3: ε* = 0.0216.
- ε* increases with d and decreases with r on this range, so uniform cutoffs use the root at r = 0.3: with 𝒯 ≤ T₀, every K with
  dist(o, ∂Δ) < δ₀ splits, δ₀ = 0.1359 (T₀ = 0.90), 0.0684 (0.95), 0.0412 (0.97), 0.0138 (0.99).
- **Complete reduction (UNREACHABLE, see the degeneration test below).** d ≤ R/4 gives ε* ≤ ε*(r, R/4) = 0.1007 (r = 0.3), 0.1049 (1/3), 0.1099 (3/8), 0.1104 (0.3795), max 0.1127
  on [0.3, 0.4]. So: **if every compact diameter-1 set with a 3- or 4-contact representation and r_J ≥ 0.28125 admits a closed
  5-cover with parts of diameter ≤ 0.887, then every five-contact K with r ∈ [0.3, 0.4] splits** (all of Open5, including dr5's
  band). With a weaker margin T₀ only the "fat" residual {min_m λ_m h_m ≥ δ₀(T₀)} ⊂ {λ_min ≥ δ₀/(R + δ₀)} remains.
- Same argument for four contacts (tetrahedron T ⊂ aff T ∋ o, d = dist(o, relbd T) ≤ R/3): Open4 reduces to 3-contact margins,
  completely if 3-contact sets have t ≤ 1 − ε*(r, R/3) (0.865 at r = 0.3, 0.860 at 1/3, 0.854 at 0.369; ρ ≥ 8r/9).

## Degeneration test (orchestrator review 12:18): the complete reduction is UNREACHABLE — SNAP is a partial reduction
- cex4 CERTIFIED (agents/cex4/out/tstar_r333_cert.json: 46-point admissible crux set, far graph at T = 0.9027929… not
  5-colourable, kissat + drat-trim) a 3-contact set J with r_J = 1/3 and t(J) ≥ 0.902793. 𝒯 is non-increasing in ρ, so
  𝒯(ρ) ≥ 0.902793 for every ρ ≤ 1/3. The complete reduction needs 𝒯(15r/16) ≤ 1 − ε*(r, √r/4) = 0.8993 (r = 0.3), 0.8951 (1/3),
  0.8924 (0.3556); since 15r/16 ≤ 1/3 for r ≤ 0.3556, it FAILS on [0.3, 0.3556] (and above 0.3556 it would need unknown
  four-contact margins ≤ 0.890 at r_J ≥ 15r/16 > 1/3, far below what any present rule gives: T4's cells ≈ 0.993; central cones
  √(10ρ/3) = 0.968 at ρ = 0.28125). Likewise Open4 → Open3 complete (needs ≤ 0.854–0.865) fails.
- Even in the best case 𝒯 = 0.902793 (only a lower bound), SNAP covers only d < 0.132 (r = 0.3) … 0.136 (r = 3/8)
  (snapnum3.py), leaving every fat configuration d ∈ [0.132, √r/4] (near-regular simplices) — exactly where the frontier
  numerics put the hardest five-contact bodies. With realistic margins the covered boundary is thinner (δ₀ = 0.0684 at 𝒯 = 0.95).
- **Status:** SNAP is a partial reduction — the light-contact boundary only — conditional on Open3/Open4 being proved with an
  explicit margin. The fat bulk of Open5 is a genuine, independent obligation.

## Reading
- 𝒯(ρ) < 1 for every ρ > 1/4 follows by compactness from Open3 ∧ Open4(0.369) ∧ T4Rule(0.369) ∧ low regime ∧ Theorem T
  (crux3 L4): the family {J : diam J = 1, 3- or 4-contact representation, r_J ≥ ρ} is closed under Hausdorff limits (limits of
  representations are representations after passing to minimal support; k ≥ 3 since r_J > 1/4), compact after centring, and t is
  continuous. So Open5's light-contact boundary — where every contact-cell rule fails (p7cert, NOGO "P7 below 3/8") — is not an
  independent obligation: given the 3-/4-contact rows with margin T₀, Open5 reduces to the fat residual {dist(o, ∂Δ) ≥ δ₀(T₀)}.
  The needed margin is NOT supplied by the present Lean rules (T4's certified cells reach ≈ 0.993; the cone rule's √(10r/3) → 1 as
  r → 3/10): 𝒯 is about the best cover of each set, so the reduction is a statement about the eventual Open3/Open4 proofs.
- Conversely every obstruction found near ∂Δ is (up to the factor 1 − ε*) an obstruction for 3-/4-contact sets.
- Constant: the naive centre (σ(o) = o_F, |p − σ(p)| ≤ εR + d) gives ε = d/(1 − R), about 3.3 times worse at r = 1/3 as d → 0
  (ratio (R + √(1 − r))/(1 − R): 3.06 at r = 0.3, 3.62 at 3/8).
