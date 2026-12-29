import Circle
import Mathlib.MeasureTheory.Measure.Haar.Basic
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Integral.Bochner.Set

/-! No continuous phase measure is required. Each label can use a
different orbit. Integrate their individual bounds over the group. -/
noncomputable section
namespace Small
open MeasureTheory Set

variable {G : Type} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [T2Space G] [MeasurableSpace G] [BorelSpace G]

def mass (a : Set G) (g : G) : ℝ := a.indicator (fun _ => 1) g

omit [Group G] [IsTopologicalGroup G] [CompactSpace G] [T2Space G] in
lemma int_mass (μ : Measure G) [IsFiniteMeasure μ] {a : Set G} (ha : IsClosed a) :
    Integrable (mass a) μ :=
  (integrable_const (1:ℝ)).indicator ha.measurableSet

omit [CompactSpace G] [T2Space G] in
lemma mass_bound (μ : Measure G) [IsFiniteMeasure μ] [Measure.IsMulLeftInvariant μ]
    {a : Set G} (ha : IsClosed a) (r : Circle → G)
    (h : ∀ g : G, ∃ S : Finset Circle, Admissible S ∧ ∀ i, r i * g ∈ a → i ∈ S) :
    24796*(∫ g, mass a g ∂μ) ≤ 1653*μ.real univ := by
  classical
  have he (i : Circle) : Integrable (fun g => mass a (r i * g)) μ := by
    exact int_mass μ (a := (fun g => r i * g) ⁻¹' a) (ha.preimage (by fun_prop))
  have hi (g : G) : (∑ i, mass a (r i * g)) ≤ 1653 := by
    obtain ⟨S,hS,hg⟩ := h g
    apply le_trans (Finset.sum_le_sum (g := fun i => if i ∈ S then (1:ℝ) else 0) ?_)
    · simpa using (show (S.card:ℝ) ≤ 1653 by exact_mod_cast circle_bound hS)
    intro i _
    by_cases h : r i * g ∈ a
    · simp [mass,h,hg _ h]
    simp [mass,h];split <;> norm_num
  have hh := integral_mono (integrable_finsetSum _ (fun i _ => he i))
    (integrable_const (μ := μ) (1653:ℝ)) hi
  rw [integral_finsetSum _ (fun i _ => he i), integral_const] at hh
  simp only [integral_mul_left_eq_self, Finset.sum_const,Finset.card_univ,
    Circle,ZMod.card,nsmul_eq_mul,smul_eq_mul] at hh
  push_cast at hh
  linarith

lemma avoid {I : Type} [Fintype I] (n : Fintype.card I = 15) (a : I → Set G)
    (hc : ∀ i, IsClosed (a i)) (r : I → Circle → G)
    (h : ∀ i g, ∃ S : Finset Circle, Admissible S ∧ ∀ j, r i j * g ∈ a i → j ∈ S) :
    ∃ g, ∀ i, g ∉ a i := by
  classical
  let μ : Measure G := Measure.haar
  have hp : 0 < μ.real univ := ENNReal.toReal_pos (isOpen_univ.measure_pos μ univ_nonempty).ne' (measure_ne_top μ _)
  by_contra! h'
  have hu (g : G) : 1 ≤ ∑ i,mass (a i) g := by
    obtain ⟨i,hi⟩ := h' g
    have hh := Finset.single_le_sum (s := Finset.univ) (f := fun i => mass (a i) g)
      (by intros;exact indicator_nonneg (by intros;exact zero_le_one) _) (Finset.mem_univ i)
    simpa [mass,hi] using hh
  have hg (i : I) := int_mass μ (hc i)
  have he := integral_mono (integrable_const (μ := μ) (1:ℝ))
    (integrable_finsetSum _ (fun i _ => hg i)) hu
  rw [integral_finsetSum _ (fun i _ => hg i),integral_const,smul_eq_mul,mul_one] at he
  have ht := Finset.sum_le_sum (s := Finset.univ) (fun i _ => mass_bound μ (hc i) (r i) (h i))
  rw [← Finset.mul_sum,Finset.sum_const,Finset.card_univ,n,nsmul_eq_mul] at ht
  push_cast at ht
  linarith

end Small
