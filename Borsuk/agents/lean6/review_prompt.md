# Statement-fidelity review: lean6's route by contact type and Theorem T4 in Lean (Borsuk n = 4)

You are a fresh reviewer. Read only this text (no tools needed). Give a verdict FAITHFUL or NOT FAITHFUL with a numbered list of concrete issues (blocking vs minor). Do not review proofs (Lean checked them); review whether the Lean STATEMENTS say what the project claims. Answer Q1–Q8 with YES/NO + one line each.

## Context
Borsuk's conjecture in R^4: every bounded K with diam K > 0 splits into 5 parts of smaller diameter. Earlier agents (a research track, a research track; reviewer FAITHFUL) reduced it in Lean: scaling/closure → compact K, diam K = 1; smallest enclosing ball B(c, R), r = R^2 ≤ 2/5 (Jung); contact normal form: c is a positive combination of m ≤ 5 affinely independent contacts (points of K on the sphere S(c,R)) with 2r ≤ 1 − 1/m; low regime r < 3/10 proved (central cones). Five contacts, r ≥ 0.38305: "P7Cell" proved in Lean (a research track).
Task given to a research track (brief): (1) state with exact hypotheses the open obligations a research track (m = 3, r ∈ [3/10, 1/3]), Open4 (m = 4, r ∈ [3/10, r4)), a research track (m = 5, r ∈ [3/10, r5)), and the certified rules T4Rule r4 and P7Rule r5; prove Borsuk4 ⟸ T4Rule r4 ∧ P7Rule r5 ∧ a research track ∧ Open4 r4 ∧ a research track r5; "take care over which contact sets a K admits (a K may have several representations)". (2) Theorem T4 (agent crux, certified): "Compact K ⊂ R^4, diam K = 1, r ≥ 0.369, with four contacts whose convex hull contains the circumcentre o ⇒ 5 parts: the deep cap {⟨x − o, n⟩ ≤ −7/32} plus four contact cylinders", where (crux's note) n is the unit normal of the contact 3-space, signed so that max over K of ⟨x − o, n⟩ ≤ 1/2, A0 = {x ∈ K : ⟨x − o, n⟩ ≤ C}, A_i = {x ∈ K : ⟨x − o, n⟩ ≥ C, ⟨x − o, p_i − p_j⟩ ≥ 0 ∀ j}; crux proves diam CAP < 1 and diam CYL_i < 1 for the outer bodies CAP = Ω ∩ {z ≤ C}, CYL_i = Ω ∩ {z ≥ C} ∩ V_i ∩ {z ≤ 1/2}, Ω = B(o, R) ∩ ⋂_a B(p_a, 1).

## Lean definitions (verbatim; E := EuclideanSpace ℝ (Fin 4), namespace Settle4)
\`\`\`lean
def Borsuk4 : Prop := ∀ K : Set E, Bornology.IsBounded K → 0 < Metric.diam K →
  ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < Metric.diam K
def Splits (K : Set E) : Prop := ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1
def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'
def contactCell (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}
def P7Cell (r₀ : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p i) < 1
-- lean6:
def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c
def T4Rule (r₄ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  r₄ ≤ R ^ 2 → ContactRep K c R 4 → Splits K
def P7Rule (r₅ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  r₅ ≤ R ^ 2 → ContactRep K c R 5 → Splits K
def Open3 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 ≤ 1/3 → ContactRep K c R 3 → Splits K
def Open4 (r₄ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 < r₄ → ContactRep K c R 4 → ¬ ContactRep K c R 3 → Splits K
def Open5 (r₅ : ℝ) : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 < r₅ → ContactRep K c R 5 → ¬ ContactRep K c R 3 → ¬ ContactRep K c R 4 → Splits K
def capBody (p : Fin 4 → E) (o n : E) (r C : ℝ) : Set E :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ ⟪x - o, n⟫_ℝ ≤ C}
def cylBody (p : Fin 4 → E) (o n : E) (r C : ℝ) (i : Fin 4) : Set E :=
  {x | dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧ C ≤ ⟪x - o, n⟫_ℝ ∧ ⟪x - o, n⟫_ℝ ≤ 1/2 ∧
    ∀ j, 0 ≤ ⟪x - o, p i - p j⟫_ℝ}
def T4Cell (r₀ C : ℝ) : Prop := ∀ (p : Fin 4 → E) (w : Fin 4 → ℝ) (o n : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ‖n‖ = 1 → (∀ a, ⟪p a - o, n⟫_ℝ = 0) →
  Metric.diam (capBody p o n r C) < 1 ∧ ∀ i, Metric.diam (cylBody p o n r C i) < 1
\`\`\`
(The same capBody/cylBody/T4Cell text, over the same E, also lives in namespace T4Red where it is proved; P7Red.P7Cell likewise; the Settle4 copies are identified with them by definitional unfolding, checked by Lean.)

## Lean theorems (statements verbatim; all compiled, no sorry)
\`\`\`lean
theorem borsuk4_of_types (r₄ r₅ : ℝ) (hT4 : T4Rule r₄) (hP7 : P7Rule r₅) (h3 : Open3) (h4 : Open4 r₄)
    (h5 : Open5 r₅) : Borsuk4
theorem types_of_borsuk4 (h : Borsuk4) (r₄ r₅ : ℝ) : T4Rule r₄ ∧ P7Rule r₅ ∧ Open3 ∧ Open4 r₄ ∧ Open5 r₅
theorem borsuk4_iff_open (r₄ r₅ : ℝ) (hT4 : T4Rule r₄) (hP7 : P7Rule r₅) : Borsuk4 ↔ Open3 ∧ Open4 r₄ ∧ Open5 r₅
theorem T4Rule_of_T4Cell (r₄ C : ℝ) (hT : T4Cell r₄ C) : T4Rule r₄
theorem P7Rule_of_P7Cell (r₅ : ℝ) (hP : P7Cell r₅) : P7Rule r₅
-- Theorem T4 (proved in Lean: reduction + exact-rational certificate checked by native_decide):
theorem T4Cell_0369 : T4Red.T4Cell (369 / 1000) (-7 / 32)
-- final glue:
theorem Settle4.T4Cell_369 : Settle4.T4Cell (369/1000) (-7/32) := T4Cell_0369
theorem Settle4.T4Rule_final : Settle4.T4Rule (369/1000)
theorem Settle4.P7Rule_final : Settle4.P7Rule (7661/20000)      -- from lean4's P7Cell (7661/20000)
theorem Settle4.borsuk4_iff_open_final :
    Settle4.Borsuk4 ↔ Settle4.Open3 ∧ Settle4.Open4 (369/1000) ∧ Settle4.Open5 (7661/20000)
\`\`\`
Route proof outline (for orientation only): K compact, diam ≤ 1; diam < 1 trivial; diam = 1: min ball (c, R); R² < 3/10 low regime; else if ContactRep K c R 3 → Open3 (rep forces R² ≤ 1/3); else if ContactRep K c R 4 → T4Rule if R² ≥ r₄ else Open4; else the normal form gives m ∈ {3,4,5} (m ≤ 2 impossible as R² ≥ 3/10), m = 5 → P7Rule if R² ≥ r₅ else Open5. T4Rule_of_T4Cell: a unit normal n of the contacts exists; replace n by −n if some x ∈ K has ⟨x − c, n⟩ > 1/2 (width ≤ 1); parts A0 = {⟨x − c, n⟩ ≤ C}, A_{i+1} = {C ≤ ⟨x − c, n⟩, ⟨x − c, p_i − p_j⟩ ≥ 0 ∀ j}; A ∩ K lies in capBody / cylBody (dist x c ≤ R from the ball, dist x p_a ≤ 1 from diam K = 1).

## Questions
Q1. Is Settle4.borsuk4_iff_open_final, with the definitions above, exactly "Borsuk(4) holds iff the three open obligations hold" (no hidden hypothesis, no vacuity)?
Q2. Do Open3, Open4 r4, Open5 r5 have the regimes the brief asks for (m = 3: [3/10, 1/3]; m = 4: [3/10, r4); m = 5: [3/10, r5))? Are the extra hypotheses (¬ContactRep 3 in Open4; ¬ContactRep 3, ¬ContactRep 4 in Open5) legitimate weakenings that keep the route correct?
Q3. Is ContactRep the right notion of "K admits an m-contact representation" (affinely independent contacts of K on S(c,R), positive weights, centre = weighted mean)?
Q4. Does T4Cell (369/1000) (-7/32) faithfully state crux's Theorem T4 on the outer bodies (C = −7/32, z ≤ 1/2 frame, Voronoi condition ⟨x − o, p_i − p_j⟩ ≥ 0, circumball dist x o² ≤ r, unit balls around the 4 contacts, positive weights so o ∈ conv)? Is anything stronger or weaker than crux's statement?
Q5. Is T4Cell non-vacuous (e.g. the regular tetrahedron with unit edges inscribed in a 3-space, r = 3/8 ≥ 0.369, weights 1/4, n its unit normal satisfies all hypotheses)? Are the bodies bounded, so diam < 1 is not a junk value?
Q6. Is T4Rule r4 the right "certified rule" form (any compact K, diam 1, min ball, R² ≥ r4, a 4-contact representation ⇒ Splits K)?
Q7. Is P7Rule r5 right, and does P7Rule_of_P7Cell make sense (contact cells of a 5-contact representation)?
Q8. Any junk-value or coercion pitfalls (Metric.diam of unbounded sets is 0; real division; ℕ casts in m) that could make a statement weaker than intended?
