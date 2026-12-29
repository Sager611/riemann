import Rule
import Checked

noncomputable section
namespace Five
open Moment Set Metric
open scoped RealInnerProductSpace

lemma sorted_box {x : W} {t : ℝ} {a : ℤ} (hn : ‖x‖^2 ≤ 3/4)
    (ht : (a:ℝ)/10 ≤ t) (hu : t ≤ 1) :
    gaps (sorted x.ofLp) t ∈ poly (H.box a) := by
  let z := sorted x.ofLp
  have he : z 0^2+z 1^2+z 2^2+z 3^2 ≤ 3/4 := by
    have hh : ∑ i, z i ^ 2 = ‖x‖^2 := by
      rw [EuclideanSpace.real_norm_sq_eq]
      exact Equiv.sum_comp (order x.ofLp) (fun i => (x i)^2)
    rw [Fin.sum_univ_four] at hh
    exact hh.le.trans hn
  have h := mono x.ofLp
  have hi : z 1 ≤ z 0 := h (show (0:J) ≤ 1 by decide)
  have hj : z 2 ≤ z 1 := h (show (1:J) ≤ 2 by decide)
  have hk : z 3 ≤ z 2 := h (show (2:J) ≤ 3 by decide)
  have aux (a b c d : ℝ) (h : a^2+b^2+c^2+d^2 ≤ 3/4) (_h₁ : b ≤ a) (h₂ : c ≤ b) (h₃ : d ≤ c) :
      a-b ≤ 1 := by
    have ht (x : ℝ) (hx : x ≤ b) : 1/16 ≤ x^2+(b+1/4)/2 := by
      linarith only [sq_nonneg (x+1/4),hx]
    linarith only [h,ht b le_rfl,ht c h₂,ht d (h₃.trans h₂),sq_nonneg (a-3/4)]
  rw [box_iff]
  change (0 ≤ z 0-z 1 ∧ z 0-z 1 ≤ 1) ∧ (0 ≤ z 1-z 2 ∧ z 1-z 2 ≤ 1) ∧
    (0 ≤ z 2-z 3 ∧ z 2-z 3 ≤ 1) ∧ _
  refine ⟨⟨sub_nonneg.mpr hi,aux _ _ _ _ he hi hj hk⟩,
    ⟨sub_nonneg.mpr hj,?_⟩,⟨sub_nonneg.mpr hk,?_⟩,ht,hu⟩
  · linarith only [he,hi,hk,sq_nonneg (z 0-1/2),sq_nonneg (z 1-1/2),
      sq_nonneg (z 2+1/2),sq_nonneg (z 3+1/2)]
  have he' := aux (-z 3) (-z 2) (-z 1) (-z 0) (by linarith)
    (by linarith) (by linarith) (by linarith)
  linarith

namespace Context

variable {p : J → W} {e : W} {S : ℝ} {c : Cell} {b : J → J → Coeff}
    (m : Context p e S c b)

lemma linear (s : Spec p c) (x y : W) :
    m.horizontal_coords s (x-y) = m.horizontal_coords s x - m.horizontal_coords s y := by
  simp [horizontal_coords]

lemma localize (s : Spec p c) (x y : W) :
    dist x y ^ 2 =
      (∑ i, (m.horizontal_coords s x i - m.horizontal_coords s y i)^2) + (⟪e,x⟫-⟪e,y⟫)^2 := by
  rw [dist_eq_norm,m.energy s (x-y),linear,inner_sub_right,EuclideanSpace.real_norm_sq_eq]
  rfl

def tail_ok (c : Cell) (v : P) := ∀ i : ℕ, 3 ≤ i → ∀ f : H, c.forms[i]? = some f → pred f v

abbrev covered (X : Set W) := ∃ A : Fin 5 → Set W, X ⊆ ⋃ i, A i ∧
    ∀ i, diam (A i ∩ X) ≤ 99999/100000

include m
theorem generalized {X : Set W} (h : both c = true)
    (hx : ∀ x ∈ X, rule p x)
    (he : ∀ x ∈ X, ‖x‖^2 ≤ 3/4)
    (ht : ∀ x ∈ X, (c.floor:ℝ)/10 ≤ ⟪e,x⟫)
    (tail : ∀ s : Spec p c, ∀ x ∈ X,
      tail_ok c (gaps (sorted (m.horizontal_coords s x).ofLp) ⟪e,x⟫)) : covered X := by
  obtain ⟨s⟩ := m.exists_spec
  refine Map.cover ?_ h
  refine ⟨fun x => (m.horizontal_coords s x).ofLp,fun x => ⟪e,x⟫,
    fun x _ => H0_sum _,fun x _ y _ => m.localize s x y,?_,?_⟩
  · intro x h'
    have hh := he x h'
    rw [m.energy s] at hh
    apply sorted_box _ (ht x h')
    · nlinarith [sq_nonneg ‖m.horizontal_coords s x‖]
    linarith [sq_nonneg ⟪e,x⟫]
  intro x h' f hf
  obtain ⟨i,hi,hi'⟩ := List.mem_iff_getElem.mp hf
  have hh : c.forms[i]? = some f := by rw [← hi',List.getElem?_eq_getElem hi]
  rcases le_or_gt 3 i with h₁|h₁
  · exact tail _ x h' i h₁ _ hh
  exact m.ordered_constraint s x (hx x h') ⟨i,by omega⟩ h₁ hh

theorem cover {X : Set W} (h : c ∈ cells)
    (hx : ∀ x ∈ X, rule p x)
    (he : ∀ x ∈ X, ‖x‖^2 ≤ 3/4)
    (ht : ∀ x ∈ X, (c.floor:ℝ)/10 ≤ ⟪e,x⟫)
    (tail : ∀ s : Spec p c, ∀ x ∈ X,
      tail_ok c (gaps (sorted (m.horizontal_coords s x).ofLp) ⟪e,x⟫)) : covered X :=
  m.generalized (verified _ h) hx he ht tail

end Context
end Five
