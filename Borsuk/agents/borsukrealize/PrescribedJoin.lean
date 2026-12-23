import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The small-sphere frame equality and the singleton-port implication. -/
open scoped BigOperators

namespace BorsukPrescribedJoin

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def gram (v : ι → κ → ℝ) (i j : ι) : ℝ := ∑ a, v i a * v j a

def frame (v : ι → κ → ℝ) (a b : κ) : ℝ := ∑ i, v i a * v i b

omit [Fintype ι] in
theorem gram_symm (v : ι → κ → ℝ) (i j : ι) : gram v i j = gram v j i := by
  simp only [gram, mul_comm]

private theorem sum_product {α β : Type*} (s : Finset α) (t : Finset β)
    (f : α → ℝ) (g : β → ℝ) :
    (∑ i ∈ s, f i) * (∑ j ∈ t, g j) = ∑ i ∈ s, ∑ j ∈ t, f i * g j := by
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]

theorem frobenius (v : ι → κ → ℝ) :
    (∑ a, ∑ b, (frame v a b)^2) = ∑ i, ∑ j, (gram v i j)^2 := by
  simp only [gram, frame, pow_two, sum_product]
  calc
    _ = ∑ a, ∑ i, ∑ b, ∑ j, (v i a * v i b) * (v j a * v j b) := by
      apply Finset.sum_congr rfl
      intro a _
      rw [Finset.sum_comm]
    _ = ∑ i, ∑ a, ∑ b, ∑ j, (v i a * v i b) * (v j a * v j b) :=
      Finset.sum_comm
    _ = ∑ i, ∑ a, ∑ j, ∑ b, (v i a * v j a) * (v i b * v j b) := by
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro a _
      rw [Finset.sum_comm]
      congr 1
      ext j
      apply Finset.sum_congr rfl
      intro b _
      ring
    _ = _ := by
      apply Finset.sum_congr rfl
      intro i _
      exact Finset.sum_comm

/-- Tight frame from sharp cardinality, row Bessel bounds and unit norms.
    The geometric proof obtains the row bounds from the orthogonal neighbours. -/
theorem tight_frame [DecidableEq κ] (v : ι → κ → ℝ)
    (hc : Fintype.card ι = 2 * Fintype.card κ)
    (hu : ∀ i, gram v i i = 1)
    (hb : ∀ i, ∑ j, (gram v i j)^2 ≤ 2) :
    ∀ a b, frame v a b = if a = b then 2 else 0 := by
  have ht : (∑ a, frame v a a) = (Fintype.card ι : ℝ) := by
    simp only [frame]
    rw [Finset.sum_comm]
    change (∑ i, gram v i i) = _
    simp [hu]
  have hs : (∑ a, ∑ b, (frame v a b)^2) ≤ 2 * (Fintype.card ι : ℝ) := by
    rw [frobenius]
    simpa only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_comm] using
      (Finset.sum_le_sum (s := (Finset.univ : Finset ι)) fun i _ => hb i)
  have hrow (a : κ) :
      (∑ b, (frame v a b - (if a = b then 2 else 0))^2) =
        (∑ b, (frame v a b)^2) - 4 * frame v a a + 4 := by
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ a),
      ← Finset.sum_erase_add _ (fun b => (frame v a b)^2) (Finset.mem_univ a)]
    have he : (∑ b ∈ (Finset.univ : Finset κ).erase a,
          (frame v a b - (if a = b then 2 else 0))^2) =
        ∑ b ∈ (Finset.univ : Finset κ).erase a, (frame v a b)^2 := by
      apply Finset.sum_congr rfl
      intro b hb'
      have hne : a ≠ b := Ne.symm (Finset.mem_erase.mp hb').1
      simp [hne]
    rw [he, ite_eq_left rfl]
    ring
  have htight :
      (∑ a, ∑ b, (frame v a b - (if a = b then 2 else 0))^2) ≤ 0 := by
    simp_rw [hrow, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    simp only [ht, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    have hcr : (Fintype.card ι : ℝ) = 2 * (Fintype.card κ : ℝ) := by exact_mod_cast hc
    linarith
  intro a b
  have ha : (∑ c, (frame v a c - (if a = c then 2 else 0))^2) ≤ 0 :=
    le_trans (Finset.single_le_sum
      (f := fun a : κ => ∑ c : κ, (frame v a c - (if a = c then 2 else 0))^2)
      (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)) (Finset.mem_univ a)) htight
  have hab : (frame v a b - (if a = b then 2 else 0))^2 ≤ 0 :=
    le_trans (Finset.single_le_sum
      (f := fun b : κ => (frame v a b - (if a = b then 2 else 0))^2)
      (fun _ _ => sq_nonneg _) (Finset.mem_univ b)) ha
  nlinarith

theorem gram_sq [DecidableEq κ] (v : ι → κ → ℝ)
    (hf : ∀ a b, frame v a b = if a = b then 2 else 0) (i j : ι) :
    (∑ k, gram v i k * gram v k j) = 2 * gram v i j := by
  simp only [gram, sum_product]
  calc
    _ = ∑ a, ∑ k, ∑ b, (v i a * v k a) * (v k b * v j b) :=
      Finset.sum_comm
    _ = ∑ a, ∑ b, ∑ k, (v i a * v k a) * (v k b * v j b) := by
      apply Finset.sum_congr rfl
      intro a _
      exact Finset.sum_comm
    _ = ∑ a, ∑ b, (v i a * v j b) * frame v a b := by
      apply Finset.sum_congr rfl
      intro a _
      apply Finset.sum_congr rfl
      intro b _
      rw [frame, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro k _
      ring
    _ = _ := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro a _
      rw [Finset.sum_eq_single a]
      · rw [hf, ite_eq_left rfl]
        ring
      · intro b _ hne
        simp [hf, Ne.symm hne]
      · simp

/-- Every label has a unique duplicate (off-diagonal Gram coefficient 1). -/
theorem equality_pairs [DecidableEq ι] [DecidableEq κ] (v : ι → κ → ℝ)
    (hc : Fintype.card ι = 2 * Fintype.card κ)
    (hu : ∀ i, gram v i i = 1)
    (hb : ∀ i, ∑ j, (gram v i j)^2 ≤ 2)
    (hn : ∀ i j, 0 ≤ gram v i j)
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
        0 < gram v i j → 0 < gram v i k → gram v j k = 0) :
    ∀ i, ∃! j, j ≠ i ∧ gram v i j = 1 := by
  have hf := tight_frame v hc hu hb
  have hss (a b : ι) : (∑ k, gram v a k * gram v k b) = 2 * gram v a b :=
    gram_sq v hf a b
  intro i
  have hsome : ∃ j, j ≠ i ∧ 0 < gram v i j := by
    by_contra h
    have hz (j : ι) (hj : j ≠ i) : gram v i j = 0 :=
      le_antisymm (le_of_not_gt (fun hp => h ⟨j, hj, hp⟩)) (hn i j)
    have hs : (∑ k, gram v i k * gram v k i) = 1 := by
      rw [Finset.sum_eq_single i]
      · simp [hu]
      · intro j _ hne
        simp [hz j hne]
      · simp
    linarith [hss i i, hu i]
  obtain ⟨j, hji, hj⟩ := hsome
  have hzero (k : ι) (hki : k ≠ i) (hkj : k ≠ j) : gram v i k = 0 := by
    by_contra hh
    have hk : 0 < gram v i k := lt_of_le_of_ne (hn i k) (Ne.symm hh)
    have hjk := htri i j k hji hki (Ne.symm hkj) hj hk
    have he : gram v j i * gram v i k ≤ ∑ u, gram v j u * gram v u k :=
      Finset.single_le_sum (fun u _ => mul_nonneg (hn j u) (hn u k)) (Finset.mem_univ i)
    rw [hss, hjk, gram_symm v j i] at he
    exact (not_le_of_gt (mul_pos hj hk)) (by simpa using he)
  have hs : (∑ k, gram v i k * gram v k i) = 1 + (gram v i j)^2 := by
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i)]
    rw [Finset.sum_eq_single j]
    · rw [hu, gram_symm v j i]
      ring
    · intro k hk hne
      simp [hzero k (Finset.mem_erase.mp hk).1 hne]
    · simp [hji]
  have heq : gram v i j = 1 := by nlinarith [hss i i, hu i]
  refine ⟨j, ⟨hji, heq⟩, ?_⟩
  intro k hk
  by_contra hne
  have hz := hzero k hk.1 hne
  linarith [hk.2]

/-- Orthogonal positive-support neighbours give the sharp row Bessel bound. -/
theorem row_bessel [DecidableEq ι] (v : ι → κ → ℝ)
    (hu : ∀ i, gram v i i = 1)
    (hn : ∀ i j, 0 ≤ gram v i j)
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
        0 < gram v i j → 0 < gram v i k → gram v j k = 0) (i : ι) :
    ∑ j, (gram v i j)^2 ≤ 2 := by
  classical
  let c := gram v i
  let s : Finset ι := Finset.univ.filter fun j => j ≠ i ∧ 0 < c j
  let w (a : κ) := ∑ j ∈ s, c j * v j a
  have hm (j : ι) (hj : j ∈ s) : j ≠ i ∧ 0 < c j := (Finset.mem_filter.mp hj).2
  have hdot : (∑ a, v i a * w a) = ∑ j ∈ s, (c j)^2 := by
    simp only [w, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro j _
    rw [show (∑ a, v i a * (c j * v j a)) = c j * (∑ a, v i a * v j a) by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro a _
      ring]
    change c j * c j = _
    ring
  have hww : (∑ a, (w a)^2) = ∑ j ∈ s, (c j)^2 := by
    simp only [w, pow_two, sum_product]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro j hj
    rw [Finset.sum_comm]
    rw [Finset.sum_eq_single j]
    · have hx : (∑ a, (c j * v j a) * (c j * v j a)) =
          (c j * c j) * gram v j j := by
        rw [gram, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro a _
        ring
      simp [hx, hu]
    · intro k hk hne
      have hx : (∑ a, (c j * v j a) * (c k * v k a)) =
          (c j * c k) * gram v j k := by
        rw [gram, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro a _
        ring
      simp [hx, htri i j k (hm j hj).1 (hm k hk).1 (Ne.symm hne) (hm j hj).2 (hm k hk).2]
    · exact fun h => False.elim (h hj)
  have hb : ∑ j ∈ s, (c j)^2 ≤ 1 := by
    have hh : 0 ≤ ∑ a, (v i a - w a)^2 := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
    have he : (∑ a, (v i a - w a)^2) =
        gram v i i - 2 * (∑ a, v i a * w a) + (∑ a, (w a)^2) := by
      rw [gram, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro a _
      ring
    rw [he, hu, hdot, hww] at hh
    linarith
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i), hu]
  have hz :
      (∑ j ∈ (Finset.univ : Finset ι).erase i, (gram v i j)^2) = ∑ j ∈ s, (c j)^2 := by
    symm
    apply Finset.sum_subset
    · intro j hj
      exact Finset.mem_erase.mpr ⟨(hm j hj).1, Finset.mem_univ _⟩
    · intro j hj hjs
      have hj0 : ¬ 0 < c j :=
        fun hp => hjs (Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_erase.mp hj).1, hp⟩)
      have heq : c j = 0 := le_antisymm (le_of_not_gt hj0) (hn i j)
      change (c j)^2 = 0
      simp [heq]
  linarith
/-- The singleton-port contradiction, with exactly the two geometric inputs used.
    The unit predicate is defined by distances outside this abstract bridge. -/
theorem no_single_port {T Y P : Type*} (p : Y → P) (unit : T → Y → Prop)
    (port : T → Y → Prop) (t₀ t₁ : T) (hne : t₀ ≠ t₁)
    (outside : ∀ t y, ¬ port t y → unit t y)
    (disjoint : ∀ t u y, t ≠ u → port t y → ¬ port u y)
    (clique : ∀ t y z, y ≠ z → port t y → port t z → p y ≠ p z)
    (notAll : ∀ t, ¬ ∀ y, unit t y)
    (invariant : ∀ t y z, p y = p z → unit t z → unit t y)
    (slicePairs : ∀ t h, ¬ unit t h → (∀ y, y ≠ h → unit t y) →
      ∀ y, y ≠ h → ∃ z, z ≠ y ∧ p z = p y) :
    ¬ ∃ h, ∀ y, port t₀ y → y = h := by
  intro ⟨h, hport⟩
  have hrest (y : Y) (hy : y ≠ h) : unit t₀ y := outside t₀ y (hy ∘ hport y)
  have hmiss : ¬ unit t₀ h := by
    intro hh
    apply notAll t₀
    intro y
    by_cases hy : y = h
    · simpa [hy] using hh
    · exact hrest y hy
  have hph : port t₀ h := by
    by_contra hp
    exact hmiss (outside t₀ h hp)
  apply notAll t₁
  intro y
  by_cases hpy : port t₁ y
  · have hy : y ≠ h := by
      rintro rfl
      exact disjoint t₀ t₁ y hne hph hpy
    obtain ⟨z, hzy, heq⟩ := slicePairs t₀ h hmiss hrest y hy
    have hpz : ¬ port t₁ z := fun hpz => clique t₁ z y hzy hpz hpy heq
    exact invariant t₁ y z heq.symm (outside t₁ z hpz)
  · exact outside t₁ y hpy

end BorsukPrescribedJoin

theorem small_sphere_pairs {ι κ : Type*} [Fintype ι] [Fintype κ]
    [DecidableEq ι] [DecidableEq κ] (v : ι → κ → ℝ)
    (hc : Fintype.card ι = 2 * Fintype.card κ)
    (hu : ∀ i, BorsukPrescribedJoin.gram v i i = 1)
    (hn : ∀ i j, 0 ≤ BorsukPrescribedJoin.gram v i j)
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      0 < BorsukPrescribedJoin.gram v i j → 0 < BorsukPrescribedJoin.gram v i k →
      BorsukPrescribedJoin.gram v j k = 0) :
    ∀ i, ∃! j, j ≠ i ∧ BorsukPrescribedJoin.gram v i j = 1 :=
  BorsukPrescribedJoin.equality_pairs v hc hu (BorsukPrescribedJoin.row_bessel v hu hn htri) hn htri

#print axioms small_sphere_pairs
#print axioms BorsukPrescribedJoin.no_single_port
